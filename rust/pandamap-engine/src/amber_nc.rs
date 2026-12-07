//! Pure-Rust, zero-dependency AMBER NetCDF-3 trajectory & restart reader/writer.
//!
//! Implements the Unidata NetCDF-3 Classic (`CDF\x01`) and 64-bit Offset (`CDF\x02`)
//! binary format following the AMBER NetCDF Trajectory & Restart Convention 1.0:
//! - Supports `coordinates(frame, atom, spatial)` (trajectories) and
//!   `coordinates(atom, spatial)` (AMBER NetCDF `.ncrst` restarts)
//! - Supports both `NC_FLOAT` (`f32`) and `NC_DOUBLE` (`f64`) coordinate/time storage
//! - Supports `NC_STREAMING` (`numrecs == 0xFFFFFFFF`) by deriving frame count from file size
//! - O(1) random-access seeking for instant snapshot frame extraction
//! - Zero external C dependencies (`libnetcdf`/`libhdf5` not required)

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

const NC_DIMENSION: u32 = 0x0000_000A;
const NC_VARIABLE: u32 = 0x0000_000B;
const NC_ATTRIBUTE: u32 = 0x0000_000C;

const NC_BYTE: u32 = 1;
const NC_CHAR: u32 = 2;
const NC_SHORT: u32 = 3;
const NC_INT: u32 = 4;
const NC_FLOAT: u32 = 5;
const NC_DOUBLE: u32 = 6;

const NC_STREAMING: u32 = 0xFFFF_FFFF;

#[derive(Debug, Clone)]
pub struct DecodedCoordFrame {
    pub frame_idx: usize,
    pub step: i32,
    pub time_ps: f32,
    pub coords_angstrom: Vec<[f32; 3]>,
}

#[derive(Debug, Clone)]
struct NcDim {
    _name: String,
    length: u32, // 0 means unlimited (record) dimension
}

#[derive(Debug, Clone)]
struct NcVar {
    name: String,
    dim_ids: Vec<usize>,
    nc_type: u32,
    begin: u64,
    is_record: bool,
    rec_bytes: u64,
    scale_factor: f64,
}

fn nc_type_size(nc_type: u32) -> io::Result<u64> {
    match nc_type {
        NC_BYTE | NC_CHAR => Ok(1),
        NC_SHORT => Ok(2),
        NC_INT | NC_FLOAT => Ok(4),
        NC_DOUBLE => Ok(8),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Unsupported NetCDF-3 type code: {}", other),
        )),
    }
}

#[inline]
fn pad4(n: u64) -> u64 {
    (4 - (n % 4)) % 4
}

fn read_u32_be<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_be_bytes(b))
}

fn read_u64_be<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_be_bytes(b))
}

fn read_nc_string<R: Read>(r: &mut R) -> io::Result<String> {
    let len = read_u32_be(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    let pad = pad4(len as u64) as usize;
    if pad > 0 {
        let mut skip = [0u8; 4];
        r.read_exact(&mut skip[..pad])?;
    }
    Ok(String::from_utf8_lossy(&buf).into_owned())
}

fn read_att_list<R: Read>(r: &mut R) -> io::Result<Vec<(String, u32, Vec<u8>)>> {
    let tag = read_u32_be(r)?;
    let nelems = read_u32_be(r)?;
    if tag == 0 {
        return Ok(Vec::new());
    }
    if tag != NC_ATTRIBUTE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Invalid NetCDF-3 attribute tag: 0x{:08X}", tag),
        ));
    }
    let mut out = Vec::with_capacity(nelems as usize);
    for _ in 0..nelems {
        let name = read_nc_string(r)?;
        let nc_type = read_u32_be(r)?;
        let count = read_u32_be(r)? as u64;
        let tsize = nc_type_size(nc_type)?;
        let byte_len = count.checked_mul(tsize).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "NetCDF attribute size overflow")
        })?;
        let mut raw = vec![0u8; byte_len as usize];
        r.read_exact(&mut raw)?;
        let pad = pad4(byte_len) as usize;
        if pad > 0 {
            let mut skip = [0u8; 4];
            r.read_exact(&mut skip[..pad])?;
        }
        out.push((name, nc_type, raw));
    }
    Ok(out)
}

fn extract_scale_factor(atts: &[(String, u32, Vec<u8>)]) -> f64 {
    for (name, nc_type, raw) in atts {
        if name == "scale_factor" {
            if *nc_type == NC_FLOAT && raw.len() >= 4 {
                return f32::from_be_bytes([raw[0], raw[1], raw[2], raw[3]]) as f64;
            }
            if *nc_type == NC_DOUBLE && raw.len() >= 8 {
                return f64::from_be_bytes([
                    raw[0], raw[1], raw[2], raw[3], raw[4], raw[5], raw[6], raw[7],
                ]);
            }
        }
    }
    1.0
}

pub struct AmberNcReader {
    file: BufReader<File>,
    pub natoms: usize,
    pub n_frames: usize,
    is_restart: bool,
    rec_stride: u64,
    coord_var: NcVar,
    time_var: Option<NcVar>,
    next_frame: usize,
    default_dt_ps: f32,
}

impl AmberNcReader {
    pub fn open<P: AsRef<Path>>(path: P, default_dt_ps: f32) -> io::Result<Self> {
        let file = File::open(path.as_ref())?;
        let file_len = file.metadata()?.len();
        let mut reader = BufReader::with_capacity(512 * 1024, file);

        let mut magic = [0u8; 4];
        reader.read_exact(&mut magic)?;
        let offset_64 = match &magic {
            b"CDF\x01" => false,
            b"CDF\x02" => true,
            b"\x89HDF" => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "This .nc file uses NetCDF-4/HDF5 container format. PandaMap's zero-dependency Rust engine natively reads AMBER NetCDF-3 Classic / 64-bit Offset (CDF\\x01 / CDF\\x02), which is AMBER's default format. Convert with cpptraj (`trajout out.nc netcdf`) if needed.",
                ));
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Not a valid AMBER NetCDF-3 file (unexpected header bytes {:02X?})",
                        magic
                    ),
                ));
            }
        };

        let raw_numrecs = read_u32_be(&mut reader)?;

        // Dimension list
        let dim_tag = read_u32_be(&mut reader)?;
        let dim_count = read_u32_be(&mut reader)?;
        let mut dims: Vec<NcDim> = Vec::new();
        if dim_tag == NC_DIMENSION {
            dims.reserve(dim_count as usize);
            for _ in 0..dim_count {
                let name = read_nc_string(&mut reader)?;
                let length = read_u32_be(&mut reader)?;
                dims.push(NcDim { _name: name, length });
            }
        } else if dim_tag != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid NetCDF-3 dim_list tag: 0x{:08X}", dim_tag),
            ));
        }

        // Global attributes (skipped/validated)
        let _global_atts = read_att_list(&mut reader)?;

        // Variable list
        let var_tag = read_u32_be(&mut reader)?;
        let var_count = read_u32_be(&mut reader)?;
        let mut vars: Vec<NcVar> = Vec::new();
        if var_tag == NC_VARIABLE {
            vars.reserve(var_count as usize);
            for _ in 0..var_count {
                let name = read_nc_string(&mut reader)?;
                let ndims = read_u32_be(&mut reader)? as usize;
                let mut dim_ids = Vec::with_capacity(ndims);
                for _ in 0..ndims {
                    let did = read_u32_be(&mut reader)? as usize;
                    if did >= dims.len() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("Variable '{}' references invalid dim_id {}", name, did),
                        ));
                    }
                    dim_ids.push(did);
                }
                let vatts = read_att_list(&mut reader)?;
                let scale_factor = extract_scale_factor(&vatts);
                let nc_type = read_u32_be(&mut reader)?;
                let _vsize = read_u32_be(&mut reader)?;
                let begin = if offset_64 {
                    read_u64_be(&mut reader)?
                } else {
                    read_u32_be(&mut reader)? as u64
                };

                let is_record = !dim_ids.is_empty() && dims[dim_ids[0]].length == 0;
                let tsize = nc_type_size(nc_type)?;
                let elems: u64 = if is_record {
                    dim_ids[1..]
                        .iter()
                        .fold(1u64, |acc, &d| acc.saturating_mul(dims[d].length as u64))
                } else {
                    dim_ids
                        .iter()
                        .fold(1u64, |acc, &d| acc.saturating_mul(dims[d].length as u64))
                };
                let unpadded = elems.saturating_mul(tsize);
                vars.push(NcVar {
                    name,
                    dim_ids,
                    nc_type,
                    begin,
                    is_record,
                    rec_bytes: unpadded,
                    scale_factor,
                });
            }
        } else if var_tag != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid NetCDF-3 var_list tag: 0x{:08X}", var_tag),
            ));
        }

        // NetCDF-3 spec: when multiple record vars exist, each record var's slab
        // is padded to a 4-byte boundary; a single record var is not padded.
        let n_rec_vars = vars.iter().filter(|v| v.is_record).count();
        if n_rec_vars > 1 {
            for v in &mut vars {
                if v.is_record {
                    v.rec_bytes += pad4(v.rec_bytes);
                }
            }
        }
        let rec_stride: u64 = vars
            .iter()
            .filter(|v| v.is_record)
            .map(|v| v.rec_bytes)
            .sum();

        let coord_var = vars
            .iter()
            .find(|v| v.name == "coordinates")
            .cloned()
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "NetCDF file has no 'coordinates' variable (not an AMBER trajectory/restart)",
                )
            })?;

        if coord_var.nc_type != NC_FLOAT && coord_var.nc_type != NC_DOUBLE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "AMBER 'coordinates' variable must be FLOAT or DOUBLE (got type {})",
                    coord_var.nc_type
                ),
            ));
        }

        let time_var = vars.iter().find(|v| v.name == "time").cloned();

        let (is_restart, natoms, n_frames) = if coord_var.is_record {
            if coord_var.dim_ids.len() != 3 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Expected 3D coordinates(frame, atom, spatial), got {} dims",
                        coord_var.dim_ids.len()
                    ),
                ));
            }
            let nat = dims[coord_var.dim_ids[1]].length as usize;
            let spatial = dims[coord_var.dim_ids[2]].length as usize;
            if spatial != 3 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Expected spatial dimension = 3, got {}", spatial),
                ));
            }
            let nf = if raw_numrecs == NC_STREAMING {
                let first_rec_begin = vars
                    .iter()
                    .filter(|v| v.is_record)
                    .map(|v| v.begin)
                    .min()
                    .unwrap_or(coord_var.begin);
                if rec_stride == 0 || file_len <= first_rec_begin {
                    0
                } else {
                    ((file_len - first_rec_begin) / rec_stride) as usize
                }
            } else {
                raw_numrecs as usize
            };
            (false, nat, nf)
        } else {
            // Single-frame AMBER NetCDF restart (.ncrst): coordinates(atom, spatial)
            if coord_var.dim_ids.len() != 2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Expected 2D restart coordinates(atom, spatial), got {} dims",
                        coord_var.dim_ids.len()
                    ),
                ));
            }
            let nat = dims[coord_var.dim_ids[0]].length as usize;
            let spatial = dims[coord_var.dim_ids[1]].length as usize;
            if spatial != 3 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Expected spatial dimension = 3, got {}", spatial),
                ));
            }
            (true, nat, 1usize)
        };

        Ok(Self {
            file: reader,
            natoms,
            n_frames,
            is_restart,
            rec_stride,
            coord_var,
            time_var,
            next_frame: 0,
            default_dt_ps,
        })
    }

    /// Random-access O(1) read of any frame index (in Angstrom).
    pub fn read_frame(&mut self, frame_idx: usize) -> io::Result<DecodedCoordFrame> {
        if frame_idx >= self.n_frames {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "Requested NetCDF frame {} out of range (n_frames={})",
                    frame_idx, self.n_frames
                ),
            ));
        }

        // Read timestamp (picoseconds)
        let mut time_ps = frame_idx as f32 * self.default_dt_ps;
        if let Some(ref tv) = self.time_var {
            let t_off = if tv.is_record {
                tv.begin + (frame_idx as u64) * self.rec_stride
            } else {
                tv.begin
            };
            self.file.seek(SeekFrom::Start(t_off))?;
            if tv.nc_type == NC_FLOAT {
                let mut b = [0u8; 4];
                self.file.read_exact(&mut b)?;
                time_ps = (f32::from_be_bytes(b) as f64 * tv.scale_factor) as f32;
            } else if tv.nc_type == NC_DOUBLE {
                let mut b = [0u8; 8];
                self.file.read_exact(&mut b)?;
                time_ps = (f64::from_be_bytes(b) * tv.scale_factor) as f32;
            }
            if !time_ps.is_finite() {
                time_ps = frame_idx as f32 * self.default_dt_ps;
            }
        }

        // Read coordinates(natoms, 3)
        let c_off = if self.is_restart {
            self.coord_var.begin
        } else {
            self.coord_var.begin + (frame_idx as u64) * self.rec_stride
        };
        self.file.seek(SeekFrom::Start(c_off))?;

        let scale = self.coord_var.scale_factor;
        let mut coords = Vec::with_capacity(self.natoms);
        if self.coord_var.nc_type == NC_FLOAT {
            let mut raw = vec![0u8; self.natoms * 12];
            self.file.read_exact(&mut raw)?;
            if (scale - 1.0).abs() < 1e-12 {
                for chunk in raw.chunks_exact(12) {
                    let x = f32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
                    let y = f32::from_be_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]);
                    let z = f32::from_be_bytes([chunk[8], chunk[9], chunk[10], chunk[11]]);
                    coords.push([x, y, z]);
                }
            } else {
                let sf = scale as f32;
                for chunk in raw.chunks_exact(12) {
                    let x = f32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]) * sf;
                    let y = f32::from_be_bytes([chunk[4], chunk[5], chunk[6], chunk[7]]) * sf;
                    let z = f32::from_be_bytes([chunk[8], chunk[9], chunk[10], chunk[11]]) * sf;
                    coords.push([x, y, z]);
                }
            }
        } else {
            let mut raw = vec![0u8; self.natoms * 24];
            self.file.read_exact(&mut raw)?;
            for chunk in raw.chunks_exact(24) {
                let x = f64::from_be_bytes(chunk[0..8].try_into().unwrap()) * scale;
                let y = f64::from_be_bytes(chunk[8..16].try_into().unwrap()) * scale;
                let z = f64::from_be_bytes(chunk[16..24].try_into().unwrap()) * scale;
                coords.push([x as f32, y as f32, z as f32]);
            }
        }

        Ok(DecodedCoordFrame {
            frame_idx,
            step: frame_idx as i32,
            time_ps,
            coords_angstrom: coords,
        })
    }

    pub fn read_next_frame(&mut self) -> io::Result<Option<DecodedCoordFrame>> {
        if self.next_frame >= self.n_frames {
            return Ok(None);
        }
        let idx = self.next_frame;
        self.next_frame += 1;
        Ok(Some(self.read_frame(idx)?))
    }
}

/// Write a standard AMBER NetCDF-3 (64-bit Offset, `CDF\x02`) trajectory file.
/// Used by `pandamap-engine make-nc` and unit tests.
pub fn write_amber_netcdf<P: AsRef<Path>>(
    path: P,
    times_ps: &[f32],
    frames: &[Vec<[f32; 3]>],
) -> io::Result<()> {
    if frames.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Cannot write empty AMBER NetCDF trajectory",
        ));
    }
    let natoms = frames[0].len();
    let n_frames = frames.len();
    if times_ps.len() != n_frames {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "times_ps length must match frames length",
        ));
    }

    fn push_u32(buf: &mut Vec<u8>, v: u32) {
        buf.extend_from_slice(&v.to_be_bytes());
    }
    fn push_u64(buf: &mut Vec<u8>, v: u64) {
        buf.extend_from_slice(&v.to_be_bytes());
    }
    fn push_nc_str(buf: &mut Vec<u8>, s: &str) {
        let b = s.as_bytes();
        push_u32(buf, b.len() as u32);
        buf.extend_from_slice(b);
        for _ in 0..pad4(b.len() as u64) {
            buf.push(0);
        }
    }
    fn push_char_att(buf: &mut Vec<u8>, name: &str, val: &str) {
        push_nc_str(buf, name);
        push_u32(buf, NC_CHAR);
        push_nc_str(buf, val);
    }

    // Build header with placeholder begin offsets for `time` and `coordinates`
    let mut hdr: Vec<u8> = Vec::with_capacity(512);
    hdr.extend_from_slice(b"CDF\x02");
    push_u32(&mut hdr, n_frames as u32);

    // Dimensions: 0=frame (unlimited), 1=spatial (3), 2=atom (natoms)
    push_u32(&mut hdr, NC_DIMENSION);
    push_u32(&mut hdr, 3);
    push_nc_str(&mut hdr, "frame");
    push_u32(&mut hdr, 0);
    push_nc_str(&mut hdr, "spatial");
    push_u32(&mut hdr, 3);
    push_nc_str(&mut hdr, "atom");
    push_u32(&mut hdr, natoms as u32);

    // Global attributes
    push_u32(&mut hdr, NC_ATTRIBUTE);
    push_u32(&mut hdr, 3);
    push_char_att(&mut hdr, "Conventions", "AMBER");
    push_char_att(&mut hdr, "ConventionVersion", "1.0");
    push_char_att(&mut hdr, "program", "PandaMap");

    // Variables: 0=time(frame) f32, 1=coordinates(frame, atom, spatial) f32
    push_u32(&mut hdr, NC_VARIABLE);
    push_u32(&mut hdr, 2);

    // Var 0: time(frame)
    push_nc_str(&mut hdr, "time");
    push_u32(&mut hdr, 1);
    push_u32(&mut hdr, 0); // dim frame
    push_u32(&mut hdr, NC_ATTRIBUTE);
    push_u32(&mut hdr, 1);
    push_char_att(&mut hdr, "units", "picosecond");
    push_u32(&mut hdr, NC_FLOAT);
    push_u32(&mut hdr, 4);
    let time_begin_pos = hdr.len();
    push_u64(&mut hdr, 0);

    // Var 1: coordinates(frame, atom, spatial)
    push_nc_str(&mut hdr, "coordinates");
    push_u32(&mut hdr, 3);
    push_u32(&mut hdr, 0); // dim frame
    push_u32(&mut hdr, 2); // dim atom
    push_u32(&mut hdr, 1); // dim spatial
    push_u32(&mut hdr, NC_ATTRIBUTE);
    push_u32(&mut hdr, 1);
    push_char_att(&mut hdr, "units", "angstrom");
    push_u32(&mut hdr, NC_FLOAT);
    let coord_vsize = (natoms as u64) * 12;
    push_u32(
        &mut hdr,
        if coord_vsize > u32::MAX as u64 {
            NC_STREAMING
        } else {
            coord_vsize as u32
        },
    );
    let coord_begin_pos = hdr.len();
    push_u64(&mut hdr, 0);

    // Patch begin offsets (data immediately follows header)
    let data_start = hdr.len() as u64;
    let time_begin = data_start;
    let coord_begin = data_start + 4;
    hdr[time_begin_pos..time_begin_pos + 8].copy_from_slice(&time_begin.to_be_bytes());
    hdr[coord_begin_pos..coord_begin_pos + 8].copy_from_slice(&coord_begin.to_be_bytes());

    let mut w = BufWriter::with_capacity(512 * 1024, File::create(path)?);
    w.write_all(&hdr)?;
    for (f, &t) in frames.iter().zip(times_ps.iter()) {
        if f.len() != natoms {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "All frames must have equal atom count",
            ));
        }
        w.write_all(&t.to_be_bytes())?;
        for c in f {
            w.write_all(&c[0].to_be_bytes())?;
            w.write_all(&c[1].to_be_bytes())?;
            w.write_all(&c[2].to_be_bytes())?;
        }
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn amber_netcdf_roundtrip_and_random_access() {
        let tmp = std::env::temp_dir().join("pandamap_test_amber_nc.nc");
        let frames = vec![
            vec![[1.25, -2.5, 3.75], [10.0, 20.5, -0.125]],
            vec![[1.50, -2.0, 4.00], [10.25, 20.75, 0.25]],
            vec![[2.00, -1.5, 4.50], [11.0, 21.0, 1.0]],
        ];
        let times = vec![0.0f32, 100.0, 200.0];
        write_amber_netcdf(&tmp, &times, &frames).unwrap();

        let mut reader = AmberNcReader::open(&tmp, 0.0).unwrap();
        assert_eq!(reader.natoms, 2);
        assert_eq!(reader.n_frames, 3);

        // Random-access frame 2 directly
        let f2 = reader.read_frame(2).unwrap();
        assert_eq!(f2.frame_idx, 2);
        assert!((f2.time_ps - 200.0).abs() < 1e-5);
        assert!((f2.coords_angstrom[1][2] - 1.0).abs() < 1e-5);

        // Sequential read from frame 0
        let f0 = reader.read_next_frame().unwrap().unwrap();
        assert!((f0.time_ps - 0.0).abs() < 1e-5);
        assert!((f0.coords_angstrom[0][0] - 1.25).abs() < 1e-5);
        let f1 = reader.read_next_frame().unwrap().unwrap();
        assert!((f1.time_ps - 100.0).abs() < 1e-5);
        let _ = reader.read_next_frame().unwrap().unwrap();
        assert!(reader.read_next_frame().unwrap().is_none());

        let _ = std::fs::remove_file(&tmp);
    }
}
