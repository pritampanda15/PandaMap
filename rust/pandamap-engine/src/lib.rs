//! PandaMap Rust interaction fingerprinting and trajectory engine.
//!
//! Native zero-dependency trajectory & topology support:
//! - Topologies: PDB, multi-MODEL PDB, PDBQT (single & multi-pose), GROMACS GRO,
//!   and AMBER PRMTOP/PARM7.
//! - Trajectories: OpenMM / CHARMM / NAMD DCD (`.dcd`), GROMACS XTC (`.xtc`),
//!   AMBER NetCDF-3 (`.nc`/`.ncdf`/`.ncrst`), AMBER ASCII `.mdcrd`/`.crd`,
//!   and AMBER `.inpcrd`/`.rst7`.

pub mod amber_mdcrd;
pub mod amber_nc;
pub mod dcd;
pub mod geometry;
pub mod interactions;
pub mod spatial_hash;
pub mod topology;
pub mod xtc;

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;
use std::time::Instant;

use amber_mdcrd::{read_amber_rst7, AmberMdcrdReader};
use amber_nc::{AmberNcReader, DecodedCoordFrame};
use dcd::DcdReader;
use geometry::Vec3;
use interactions::{
    analyze_coord_batch_parallel, analyze_models_parallel, analyze_xtc_batch_parallel,
    export_snapshot_pdbs, select_snapshot_indices, write_analysis_outputs, DetectConfig,
    ExportedSnapshot, FrameAnalysis, SnapshotSpec,
};
use topology::{load_topology, prepare_system, AtomRecord};
use xtc::{RawXtcFrame, XtcReader};

#[derive(Debug, Clone)]
pub struct RunOptions {
    pub topology_path: String,
    pub traj_path: Option<String>,
    pub out_dir: String,
    pub ligand_resname: Option<String>,
    pub ligand_chain: Option<String>,
    pub ligand_resnum: Option<i32>,
    pub every_ps: Option<f64>,
    pub stride: Option<usize>,
    pub start_ps: Option<f64>,
    pub end_ps: Option<f64>,
    pub dt_ps: f32,
    pub water_shell_a: f64,
    pub write_fingerprints: bool,
    pub export_snapshots: bool,
    pub detect: DetectConfig,
}

pub struct RunResult {
    pub n_frames: usize,
    pub elapsed_sec: f64,
    pub snapshots: Vec<ExportedSnapshot>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TrajFormat {
    Xtc,
    Dcd,
    AmberNetCdf,
    AmberMdcrd,
    AmberRst7,
}

fn detect_traj_format(path: &str) -> io::Result<TrajFormat> {
    let mut magic = [0u8; 8];
    let mut f = File::open(path)?;
    let n = f.read(&mut magic)?;
    if n >= 4 {
        let m4 = [magic[0], magic[1], magic[2], magic[3]];
        if &m4 == b"CDF\x01" || &m4 == b"CDF\x02" || &m4 == b"\x89HDF" {
            return Ok(TrajFormat::AmberNetCdf);
        }
        if i32::from_be_bytes(m4) == 1995 {
            return Ok(TrajFormat::Xtc);
        }
        if n >= 8
            && (i32::from_le_bytes(m4) == 84 || i32::from_be_bytes(m4) == 84)
            && &magic[4..8] == b"CORD"
        {
            return Ok(TrajFormat::Dcd);
        }
    }
    let ext = Path::new(path)
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "xtc" => Ok(TrajFormat::Xtc),
        "dcd" => Ok(TrajFormat::Dcd),
        "nc" | "ncdf" | "netcdf" | "ncrst" => Ok(TrajFormat::AmberNetCdf),
        "mdcrd" | "crd" | "trj" => Ok(TrajFormat::AmberMdcrd),
        "inpcrd" | "rst7" | "rst" => Ok(TrajFormat::AmberRst7),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Unrecognized trajectory format for '{}'. Supported: OpenMM/CHARMM .dcd, GROMACS .xtc, AMBER NetCDF .nc/.ncdf/.ncrst, AMBER ASCII .mdcrd/.crd/.inpcrd/.rst7",
                path
            ),
        )),
    }
}

fn hydrate_coords(atoms: &mut [AtomRecord], coords: &[[f32; 3]]) -> io::Result<()> {
    if atoms.len() != coords.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Atom count mismatch: topology has {} atoms but frame 0 has {}",
                atoms.len(),
                coords.len()
            ),
        ));
    }
    for (a, c) in atoms.iter_mut().zip(coords.iter()) {
        a.coord = Vec3::new(c[0] as f64, c[1] as f64, c[2] as f64);
    }
    Ok(())
}

/// Execute full trajectory (PDB/GRO/PRMTOP + XTC/NC/MDCRD/RST7) or multi-model (PDB/PDBQT) analysis.
pub fn run_trajectory_analysis(opts: &RunOptions) -> io::Result<RunResult> {
    let t0 = Instant::now();
    let mut topo = load_topology(&opts.topology_path)?;
    let mut natoms_topo = topo.atoms.len();
    let out_dir = Path::new(&opts.out_dir);
    let snap_spec = SnapshotSpec {
        every_ps: opts.every_ps,
        stride: opts.stride,
        start_ps: opts.start_ps,
        end_ps: opts.end_ps,
        water_shell_a: opts.water_shell_a,
    };

    if let Some(ref traj_path) = opts.traj_path {
        match detect_traj_format(traj_path)? {
            TrajFormat::Xtc => {
                let mut reader = XtcReader::open(traj_path)?;
                let mut first_raw = reader.read_next_raw()?;
                if let Some(ref raw0) = first_raw {
                    if !topo.reconcile_altlocs_for_traj(raw0.natoms) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "Atom count mismatch: topology has {} atoms but XTC frame 0 has {}",
                                natoms_topo, raw0.natoms
                            ),
                        ));
                    }
                    natoms_topo = topo.atoms.len();
                    if !topo.has_coords {
                        let dec0 = raw0.decode()?;
                        hydrate_coords(&mut topo.atoms, &dec0.coords_angstrom)?;
                    }
                }
                let sys = prepare_system(
                    topo.atoms,
                    opts.ligand_resname.as_deref(),
                    opts.ligand_chain.as_deref(),
                    opts.ligand_resnum,
                )?;

                let batch_size = 512usize;
                let mut all_results: Vec<FrameAnalysis> = Vec::new();
                let mut raw_batch: Vec<RawXtcFrame> = Vec::with_capacity(batch_size);

                loop {
                    raw_batch.clear();
                    if let Some(r0) = first_raw.take() {
                        raw_batch.push(r0);
                    }
                    while raw_batch.len() < batch_size {
                        match reader.read_next_raw()? {
                            Some(raw) => {
                                if raw.natoms != natoms_topo {
                                    return Err(io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        format!(
                                            "Atom count mismatch: topology has {} atoms but XTC frame {} has {}",
                                            natoms_topo, raw.frame_idx, raw.natoms
                                        ),
                                    ));
                                }
                                raw_batch.push(raw);
                            }
                            None => break,
                        }
                    }
                    if raw_batch.is_empty() {
                        break;
                    }
                    let analyzed = analyze_xtc_batch_parallel(&sys, &raw_batch, &opts.detect)?;
                    all_results.extend(analyzed);
                }

                if all_results.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("No frames found in XTC trajectory: {}", traj_path),
                    ));
                }

                let snapshots = if opts.export_snapshots {
                    let chosen_indices = select_snapshot_indices(&all_results, &snap_spec);
                    let chosen_set: HashSet<usize> = chosen_indices.iter().copied().collect();
                    let mut decoded_selected: Vec<(usize, &FrameAnalysis, Vec<[f32; 3]>)> =
                        Vec::with_capacity(chosen_set.len());

                    if !chosen_set.is_empty() {
                        let mut r2 = XtcReader::open(traj_path)?;
                        let max_needed = *chosen_indices.iter().max().unwrap();
                        for idx in 0..=max_needed {
                            if chosen_set.contains(&idx) {
                                if let Some(raw) = r2.read_next_raw()? {
                                    let dec = raw.decode()?;
                                    decoded_selected.push((
                                        idx,
                                        &all_results[idx],
                                        dec.coords_angstrom,
                                    ));
                                }
                            } else if r2.skip_next()?.is_none() {
                                break;
                            }
                        }
                    }
                    export_snapshot_pdbs(out_dir, &sys, &decoded_selected, opts.water_shell_a, true)?
                } else {
                    Vec::new()
                };

                let elapsed = t0.elapsed().as_secs_f64();
                write_analysis_outputs(
                    out_dir,
                    &sys,
                    &all_results,
                    &snapshots,
                    elapsed,
                    opts.write_fingerprints,
                )?;
                Ok(RunResult {
                    n_frames: all_results.len(),
                    elapsed_sec: elapsed,
                    snapshots,
                })
            }

            TrajFormat::Dcd => {
                let mut reader = DcdReader::open(traj_path, opts.dt_ps)?;
                if !topo.reconcile_altlocs_for_traj(reader.natoms) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Atom count mismatch: topology has {} atoms but DCD trajectory has {}",
                            natoms_topo, reader.natoms
                        ),
                    ));
                }
                if reader.n_frames == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("No frames found in DCD trajectory: {}", traj_path),
                    ));
                }

                let mut first_frame: Option<DecodedCoordFrame> = None;
                if !topo.has_coords {
                    let f0 = reader.read_next_frame()?.ok_or_else(|| {
                        io::Error::new(io::ErrorKind::UnexpectedEof, "Empty DCD trajectory file")
                    })?;
                    hydrate_coords(&mut topo.atoms, &f0.coords_angstrom)?;
                    first_frame = Some(f0);
                }

                let sys = prepare_system(
                    topo.atoms,
                    opts.ligand_resname.as_deref(),
                    opts.ligand_chain.as_deref(),
                    opts.ligand_resnum,
                )?;

                let batch_size = 256usize;
                let mut all_results: Vec<FrameAnalysis> = Vec::with_capacity(reader.n_frames);
                let mut batch: Vec<DecodedCoordFrame> = Vec::with_capacity(batch_size);

                loop {
                    batch.clear();
                    if let Some(f0) = first_frame.take() {
                        batch.push(f0);
                    }
                    while batch.len() < batch_size {
                        match reader.read_next_frame()? {
                            Some(fr) => batch.push(fr),
                            None => break,
                        }
                    }
                    if batch.is_empty() {
                        break;
                    }
                    let analyzed = analyze_coord_batch_parallel(&sys, &batch, &opts.detect);
                    all_results.extend(analyzed);
                }

                // O(1) random-access snapshot extraction via fixed DCD frame stride!
                let snapshots = if opts.export_snapshots {
                    let chosen_indices = select_snapshot_indices(&all_results, &snap_spec);
                    let mut decoded_selected: Vec<(usize, &FrameAnalysis, Vec<[f32; 3]>)> =
                        Vec::with_capacity(chosen_indices.len());
                    for idx in chosen_indices {
                        let fr = reader.read_frame(idx)?;
                        decoded_selected.push((idx, &all_results[idx], fr.coords_angstrom));
                    }
                    let has_time = all_results.len() > 1
                        && (all_results.last().unwrap().time_ps - all_results[0].time_ps).abs()
                            > 1e-6;
                    export_snapshot_pdbs(
                        out_dir,
                        &sys,
                        &decoded_selected,
                        opts.water_shell_a,
                        has_time,
                    )?
                } else {
                    Vec::new()
                };

                let elapsed = t0.elapsed().as_secs_f64();
                write_analysis_outputs(
                    out_dir,
                    &sys,
                    &all_results,
                    &snapshots,
                    elapsed,
                    opts.write_fingerprints,
                )?;
                Ok(RunResult {
                    n_frames: all_results.len(),
                    elapsed_sec: elapsed,
                    snapshots,
                })
            }

            TrajFormat::AmberNetCdf => {
                let mut reader = AmberNcReader::open(traj_path, opts.dt_ps)?;
                if !topo.reconcile_altlocs_for_traj(reader.natoms) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "Atom count mismatch: topology has {} atoms but NetCDF has {}",
                            natoms_topo, reader.natoms
                        ),
                    ));
                }
                if reader.n_frames == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("No frames found in AMBER NetCDF trajectory: {}", traj_path),
                    ));
                }

                let mut first_frame: Option<DecodedCoordFrame> = None;
                if !topo.has_coords {
                    let f0 = reader.read_next_frame()?.ok_or_else(|| {
                        io::Error::new(io::ErrorKind::UnexpectedEof, "Empty AMBER NetCDF file")
                    })?;
                    hydrate_coords(&mut topo.atoms, &f0.coords_angstrom)?;
                    first_frame = Some(f0);
                }

                let sys = prepare_system(
                    topo.atoms,
                    opts.ligand_resname.as_deref(),
                    opts.ligand_chain.as_deref(),
                    opts.ligand_resnum,
                )?;

                let batch_size = 256usize;
                let mut all_results: Vec<FrameAnalysis> = Vec::with_capacity(reader.n_frames);
                let mut batch: Vec<DecodedCoordFrame> = Vec::with_capacity(batch_size);

                loop {
                    batch.clear();
                    if let Some(f0) = first_frame.take() {
                        batch.push(f0);
                    }
                    while batch.len() < batch_size {
                        match reader.read_next_frame()? {
                            Some(fr) => batch.push(fr),
                            None => break,
                        }
                    }
                    if batch.is_empty() {
                        break;
                    }
                    let analyzed = analyze_coord_batch_parallel(&sys, &batch, &opts.detect);
                    all_results.extend(analyzed);
                }

                // O(1) random-access snapshot extraction via NetCDF fixed record stride!
                let snapshots = if opts.export_snapshots {
                    let chosen_indices = select_snapshot_indices(&all_results, &snap_spec);
                    let mut decoded_selected: Vec<(usize, &FrameAnalysis, Vec<[f32; 3]>)> =
                        Vec::with_capacity(chosen_indices.len());
                    for idx in chosen_indices {
                        let fr = reader.read_frame(idx)?;
                        decoded_selected.push((idx, &all_results[idx], fr.coords_angstrom));
                    }
                    let has_time = all_results.len() > 1
                        && (all_results.last().unwrap().time_ps - all_results[0].time_ps).abs()
                            > 1e-6;
                    export_snapshot_pdbs(
                        out_dir,
                        &sys,
                        &decoded_selected,
                        opts.water_shell_a,
                        has_time,
                    )?
                } else {
                    Vec::new()
                };

                let elapsed = t0.elapsed().as_secs_f64();
                write_analysis_outputs(
                    out_dir,
                    &sys,
                    &all_results,
                    &snapshots,
                    elapsed,
                    opts.write_fingerprints,
                )?;
                Ok(RunResult {
                    n_frames: all_results.len(),
                    elapsed_sec: elapsed,
                    snapshots,
                })
            }

            TrajFormat::AmberMdcrd => {
                let mut reader = AmberMdcrdReader::open(traj_path, natoms_topo, opts.dt_ps)?;
                let mut first_frame: Option<DecodedCoordFrame> = None;
                if !topo.has_coords {
                    let f0 = reader.read_next_frame()?.ok_or_else(|| {
                        io::Error::new(io::ErrorKind::UnexpectedEof, "Empty AMBER mdcrd file")
                    })?;
                    hydrate_coords(&mut topo.atoms, &f0.coords_angstrom)?;
                    first_frame = Some(f0);
                }

                let sys = prepare_system(
                    topo.atoms,
                    opts.ligand_resname.as_deref(),
                    opts.ligand_chain.as_deref(),
                    opts.ligand_resnum,
                )?;

                let batch_size = 256usize;
                let mut all_results: Vec<FrameAnalysis> = Vec::new();
                let mut batch: Vec<DecodedCoordFrame> = Vec::with_capacity(batch_size);

                loop {
                    batch.clear();
                    if let Some(f0) = first_frame.take() {
                        batch.push(f0);
                    }
                    while batch.len() < batch_size {
                        match reader.read_next_frame()? {
                            Some(fr) => batch.push(fr),
                            None => break,
                        }
                    }
                    if batch.is_empty() {
                        break;
                    }
                    let analyzed = analyze_coord_batch_parallel(&sys, &batch, &opts.detect);
                    all_results.extend(analyzed);
                }

                if all_results.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("No frames found in AMBER mdcrd trajectory: {}", traj_path),
                    ));
                }

                let snapshots = if opts.export_snapshots {
                    let chosen_indices = select_snapshot_indices(&all_results, &snap_spec);
                    let chosen_set: HashSet<usize> = chosen_indices.iter().copied().collect();
                    let mut decoded_selected: Vec<(usize, &FrameAnalysis, Vec<[f32; 3]>)> =
                        Vec::with_capacity(chosen_set.len());
                    if !chosen_set.is_empty() {
                        let mut r2 = AmberMdcrdReader::open(traj_path, natoms_topo, opts.dt_ps)?;
                        let max_needed = *chosen_indices.iter().max().unwrap();
                        for idx in 0..=max_needed {
                            if let Some(fr) = r2.read_next_frame()? {
                                if chosen_set.contains(&idx) {
                                    decoded_selected.push((
                                        idx,
                                        &all_results[idx],
                                        fr.coords_angstrom,
                                    ));
                                }
                            } else {
                                break;
                            }
                        }
                    }
                    let use_time = opts.dt_ps > 0.0 && opts.every_ps.is_some();
                    export_snapshot_pdbs(
                        out_dir,
                        &sys,
                        &decoded_selected,
                        opts.water_shell_a,
                        use_time,
                    )?
                } else {
                    Vec::new()
                };

                let elapsed = t0.elapsed().as_secs_f64();
                write_analysis_outputs(
                    out_dir,
                    &sys,
                    &all_results,
                    &snapshots,
                    elapsed,
                    opts.write_fingerprints,
                )?;
                Ok(RunResult {
                    n_frames: all_results.len(),
                    elapsed_sec: elapsed,
                    snapshots,
                })
            }

            TrajFormat::AmberRst7 => {
                let frame = read_amber_rst7(traj_path, natoms_topo)?;
                if !topo.has_coords {
                    hydrate_coords(&mut topo.atoms, &frame.coords_angstrom)?;
                }
                let sys = prepare_system(
                    topo.atoms,
                    opts.ligand_resname.as_deref(),
                    opts.ligand_chain.as_deref(),
                    opts.ligand_resnum,
                )?;
                let all_results = analyze_coord_batch_parallel(&sys, &[frame.clone()], &opts.detect);
                let snapshots = if opts.export_snapshots {
                    let selected = vec![(0usize, &all_results[0], frame.coords_angstrom)];
                    export_snapshot_pdbs(out_dir, &sys, &selected, opts.water_shell_a, false)?
                } else {
                    Vec::new()
                };
                let elapsed = t0.elapsed().as_secs_f64();
                write_analysis_outputs(
                    out_dir,
                    &sys,
                    &all_results,
                    &snapshots,
                    elapsed,
                    opts.write_fingerprints,
                )?;
                Ok(RunResult {
                    n_frames: all_results.len(),
                    elapsed_sec: elapsed,
                    snapshots,
                })
            }
        }
    } else {
        if !topo.has_coords {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "AMBER .prmtop/.parm7 topology contains no atom coordinates; provide a trajectory or restart file with --traj (e.g. prod.nc, prod.mdcrd, or complex.rst7).",
            ));
        }
        let sys = prepare_system(
            topo.atoms,
            opts.ligand_resname.as_deref(),
            opts.ligand_chain.as_deref(),
            opts.ligand_resnum,
        )?;
        let models = topo.models;
        let all_results = analyze_models_parallel(&sys, &models, opts.dt_ps, &opts.detect);
        let use_time = opts.dt_ps > 0.0 && opts.every_ps.is_some();
        let snapshots = if opts.export_snapshots {
            let chosen = select_snapshot_indices(&all_results, &snap_spec);
            let selected: Vec<(usize, &FrameAnalysis, Vec<[f32; 3]>)> = chosen
                .into_iter()
                .map(|i| (i, &all_results[i], models[i].clone()))
                .collect();
            export_snapshot_pdbs(out_dir, &sys, &selected, opts.water_shell_a, use_time)?
        } else {
            Vec::new()
        };
        let elapsed = t0.elapsed().as_secs_f64();
        write_analysis_outputs(
            out_dir,
            &sys,
            &all_results,
            &snapshots,
            elapsed,
            opts.write_fingerprints,
        )?;
        Ok(RunResult {
            n_frames: all_results.len(),
            elapsed_sec: elapsed,
            snapshots,
        })
    }
}
