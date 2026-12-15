//! Native zero-dependency OpenMM / CHARMM / NAMD binary DCD trajectory reader & writer.
//!
//! Supports:
//! - Standard 32-bit Fortran sequential record DCD files (OpenMM `DCDReporter`,
//!   NAMD, CHARMM, MDTraj, VMD) in both little-endian and big-endian byte orders
//! - CHARMM-24 (OpenMM default) and X-PLOR header variants
//! - Periodic 48-byte (`6 x f64`) unit-cell crystal records
//! - Automatic authoritative frame counting from file length (resilient even when
//!   OpenMM/NAMD trajectories were truncated mid-run or left `n_frames = 0` in header)
//! - O(1) random-access `read_frame(idx)` seeking via fixed per-frame byte stride

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};

use crate::amber_nc::DecodedCoordFrame;

/// 1 AKMA time unit in picoseconds (CHARMM / OpenMM DCD convention).
const AKMA_TO_PS: f64 = 0.04888821290839616;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Endian {
    Little,
    Big,
}

impl Endian {
    #[inline]
    fn i32(self, b: [u8; 4]) -> i32 {
        match self {
            Endian::Little => i32::from_le_bytes(b),
            Endian::Big => i32::from_be_bytes(b),
        }
    }

    #[inline]
    fn f32(self, b: [u8; 4]) -> f32 {
        match self {
            Endian::Little => f32::from_le_bytes(b),
            Endian::Big => f32::from_be_bytes(b),
        }
    }

    #[inline]
    fn f64(self, b: [u8; 8]) -> f64 {
        match self {
            Endian::Little => f64::from_le_bytes(b),
            Endian::Big => f64::from_be_bytes(b),
        }
    }
}

fn read_exact_4<R: Read>(r: &mut R) -> io::Result<[u8; 4]> {
    let mut buf = [0u8; 4];
    r.read_exact(&mut buf)?;
    Ok(buf)
}

fn read_record<R: Read>(r: &mut R, endian: Endian) -> io::Result<Vec<u8>> {
    let len_start = endian.i32(read_exact_4(r)?);
    if len_start < 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Invalid negative DCD Fortran record length: {}", len_start),
        ));
    }
    let mut payload = vec![0u8; len_start as usize];
    r.read_exact(&mut payload)?;
    let len_end = endian.i32(read_exact_4(r)?);
    if len_end != len_start {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Corrupt DCD Fortran record framing (start={}, end={})",
                len_start, len_end
            ),
        ));
    }
    Ok(payload)
}

pub struct DcdReader {
    file: BufReader<File>,
    endian: Endian,
    pub natoms: usize,
    pub n_frames: usize,
    pub has_unit_cell: bool,
    pub has_4d: bool,
    pub start_ps: f64,
    pub dt_ps: f64,
    data_offset: u64,
    frame_stride: u64,
    next_frame: usize,
    raw_buf: Vec<u8>,
}

impl DcdReader {
    /// Open an OpenMM / CHARMM / NAMD `.dcd` trajectory file.
    ///
    /// If `dt_ps_override > 0.0`, it overrides the header timestep.
    pub fn open(path: &str, dt_ps_override: f32) -> io::Result<Self> {
        let f = File::open(path)?;
        let file_len = f.metadata()?.len();
        let mut reader = BufReader::with_capacity(256 * 1024, f);

        // Record 1: 84-byte DCD header; auto-detect endianness from leading length=84
        let hdr_len_bytes = read_exact_4(&mut reader)?;
        let endian = if i32::from_le_bytes(hdr_len_bytes) == 84 {
            Endian::Little
        } else if i32::from_be_bytes(hdr_len_bytes) == 84 {
            Endian::Big
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Not a valid DCD trajectory (expected 84-byte header record, got {:?})",
                    hdr_len_bytes
                ),
            ));
        };

        let mut hdr = [0u8; 84];
        reader.read_exact(&mut hdr)?;
        let hdr_end = endian.i32(read_exact_4(&mut reader)?);
        if hdr_end != 84 || &hdr[0..4] != b"CORD" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Invalid DCD header: expected 'CORD' magic and 84-byte framing",
            ));
        }

        let n_frames_hdr = endian.i32([hdr[4], hdr[5], hdr[6], hdr[7]]).max(0) as usize;
        let istart = endian.i32([hdr[8], hdr[9], hdr[10], hdr[11]]);
        let nsavc = endian.i32([hdr[12], hdr[13], hdr[14], hdr[15]]).max(1);
        let nfixed = endian.i32([hdr[36], hdr[37], hdr[38], hdr[39]]);
        if nfixed != 0 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!(
                    "DCD trajectories with fixed-atom compression (nfixed={}) are not supported",
                    nfixed
                ),
            ));
        }

        let charmm_version = endian.i32([hdr[80], hdr[81], hdr[82], hdr[83]]);
        let (delta_akma, has_unit_cell, has_4d) = if charmm_version != 0 {
            let d = endian.f32([hdr[40], hdr[41], hdr[42], hdr[43]]) as f64;
            let uc = endian.i32([hdr[44], hdr[45], hdr[46], hdr[47]]) != 0;
            let d4 = endian.i32([hdr[48], hdr[49], hdr[50], hdr[51]]) != 0;
            (d, uc, d4)
        } else {
            let d = endian.f64([
                hdr[40], hdr[41], hdr[42], hdr[43], hdr[44], hdr[45], hdr[46], hdr[47],
            ]);
            (d, false, false)
        };

        // Record 2: title block (4-byte ntitle + ntitle * 80 bytes)
        let _title_rec = read_record(&mut reader, endian)?;

        // Record 3: atom count (4-byte i32)
        let nat_rec = read_record(&mut reader, endian)?;
        if nat_rec.len() != 4 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid DCD natoms record length: {}", nat_rec.len()),
            ));
        }
        let natoms = endian.i32([nat_rec[0], nat_rec[1], nat_rec[2], nat_rec[3]]);
        if natoms <= 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Invalid DCD atom count: {}", natoms),
            ));
        }
        let natoms = natoms as usize;

        let data_offset = reader.stream_position()?;
        let coord_block_bytes = (natoms as u64) * 4 + 8;
        let uc_bytes = if has_unit_cell { 48u64 + 8 } else { 0 };
        let extra_4d_bytes = if has_4d { coord_block_bytes } else { 0 };
        let frame_stride = uc_bytes + 3 * coord_block_bytes + extra_4d_bytes;

        let n_frames_file = if frame_stride > 0 && file_len >= data_offset {
            ((file_len - data_offset) / frame_stride) as usize
        } else {
            n_frames_hdr
        };
        let n_frames = if n_frames_file > 0 {
            n_frames_file
        } else {
            n_frames_hdr
        };

        let (start_ps, dt_ps) = if dt_ps_override > 0.0 {
            (0.0, dt_ps_override as f64)
        } else if delta_akma.is_finite() && delta_akma > 0.0 {
            let step_ps = delta_akma * AKMA_TO_PS;
            let frame_dt = step_ps * (nsavc as f64);
            let t0 = if istart > 0 {
                (istart as f64) * step_ps
            } else {
                0.0
            };
            (t0, frame_dt)
        } else {
            (0.0, 0.0)
        };

        Ok(Self {
            file: reader,
            endian,
            natoms,
            n_frames,
            has_unit_cell,
            has_4d,
            start_ps,
            dt_ps,
            data_offset,
            frame_stride,
            next_frame: 0,
            raw_buf: vec![0u8; frame_stride as usize],
        })
    }

    #[inline]
    fn decode_current_buffer(&self, frame_idx: usize) -> io::Result<DecodedCoordFrame> {
        let mut off = 0usize;
        if self.has_unit_cell {
            let uc_len = self.endian.i32([
                self.raw_buf[off],
                self.raw_buf[off + 1],
                self.raw_buf[off + 2],
                self.raw_buf[off + 3],
            ]);
            if uc_len != 48 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Unexpected DCD unit-cell record length {} at frame {}",
                        uc_len, frame_idx
                    ),
                ));
            }
            off += 56;
        }

        let expected_bytes = (self.natoms * 4) as i32;
        let x_start = off + 4;
        let x_len = self.endian.i32([
            self.raw_buf[off],
            self.raw_buf[off + 1],
            self.raw_buf[off + 2],
            self.raw_buf[off + 3],
        ]);
        if x_len != expected_bytes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "DCD X-coordinate record length mismatch at frame {} (got {}, expected {})",
                    frame_idx, x_len, expected_bytes
                ),
            ));
        }
        let block_stride = self.natoms * 4 + 8;
        let y_start = x_start + block_stride;
        let z_start = y_start + block_stride;

        let mut coords = Vec::with_capacity(self.natoms);
        for i in 0..self.natoms {
            let bi = i * 4;
            let x = self.endian.f32([
                self.raw_buf[x_start + bi],
                self.raw_buf[x_start + bi + 1],
                self.raw_buf[x_start + bi + 2],
                self.raw_buf[x_start + bi + 3],
            ]);
            let y = self.endian.f32([
                self.raw_buf[y_start + bi],
                self.raw_buf[y_start + bi + 1],
                self.raw_buf[y_start + bi + 2],
                self.raw_buf[y_start + bi + 3],
            ]);
            let z = self.endian.f32([
                self.raw_buf[z_start + bi],
                self.raw_buf[z_start + bi + 1],
                self.raw_buf[z_start + bi + 2],
                self.raw_buf[z_start + bi + 3],
            ]);
            coords.push([x, y, z]);
        }

        let time_ps = (self.start_ps + (frame_idx as f64) * self.dt_ps) as f32;
        Ok(DecodedCoordFrame {
            frame_idx,
            step: frame_idx as i32,
            time_ps,
            coords_angstrom: coords,
        })
    }

    /// Read the next sequential frame from the DCD trajectory.
    pub fn read_next_frame(&mut self) -> io::Result<Option<DecodedCoordFrame>> {
        if self.next_frame >= self.n_frames {
            return Ok(None);
        }
        let idx = self.next_frame;
        self.file.read_exact(&mut self.raw_buf)?;
        self.next_frame += 1;
        Ok(Some(self.decode_current_buffer(idx)?))
    }

    /// O(1) random-access frame read by 0-based index.
    pub fn read_frame(&mut self, frame_idx: usize) -> io::Result<DecodedCoordFrame> {
        if frame_idx >= self.n_frames {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "DCD frame index {} out of range (n_frames={})",
                    frame_idx, self.n_frames
                ),
            ));
        }
        let pos = self.data_offset + (frame_idx as u64) * self.frame_stride;
        self.file.seek(SeekFrom::Start(pos))?;
        self.file.read_exact(&mut self.raw_buf)?;
        self.next_frame = frame_idx + 1;
        self.decode_current_buffer(frame_idx)
    }
}

/// Write an OpenMM-compatible CHARMM-24 little-endian `.dcd` trajectory file.
///
/// Coordinates are expected in Ångströms (`[x, y, z]`). Includes a 48-byte
/// orthorhombic unit-cell record per frame just like OpenMM's `DCDReporter`.
pub fn write_openmm_dcd(
    path: &str,
    frames: &[Vec<[f32; 3]>],
    dt_ps: f32,
    box_lengths_a: [f64; 3],
) -> io::Result<()> {
    if frames.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Cannot write empty DCD trajectory",
        ));
    }
    let natoms = frames[0].len();
    for (fi, fr) in frames.iter().enumerate() {
        if fr.len() != natoms {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "Frame {} has {} atoms, expected {}",
                    fi,
                    fr.len(),
                    natoms
                ),
            ));
        }
    }

    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);

    // Record 1: 84-byte CHARMM-24 / OpenMM header
    let mut hdr = [0u8; 84];
    hdr[0..4].copy_from_slice(b"CORD");
    hdr[4..8].copy_from_slice(&(frames.len() as i32).to_le_bytes());
    hdr[8..12].copy_from_slice(&0i32.to_le_bytes());   // istart
    hdr[12..16].copy_from_slice(&1i32.to_le_bytes());  // nsavc = 1
    hdr[16..20].copy_from_slice(&(frames.len() as i32).to_le_bytes());
    let delta_akma = if dt_ps > 0.0 {
        (dt_ps as f64 / AKMA_TO_PS) as f32
    } else {
        0.0f32
    };
    hdr[40..44].copy_from_slice(&delta_akma.to_le_bytes());
    hdr[44..48].copy_from_slice(&1i32.to_le_bytes());  // has_unit_cell = 1
    hdr[80..84].copy_from_slice(&24i32.to_le_bytes()); // CHARMM version 24 (OpenMM standard)

    w.write_all(&84i32.to_le_bytes())?;
    w.write_all(&hdr)?;
    w.write_all(&84i32.to_le_bytes())?;

    // Record 2: title block (1 line of 80 bytes)
    let mut title = [b' '; 80];
    let msg = b"Created by OpenMM / PandaMap Rust engine";
    title[..msg.len()].copy_from_slice(msg);
    let title_rec_len = 84i32;
    w.write_all(&title_rec_len.to_le_bytes())?;
    w.write_all(&1i32.to_le_bytes())?;
    w.write_all(&title)?;
    w.write_all(&title_rec_len.to_le_bytes())?;

    // Record 3: atom count
    w.write_all(&4i32.to_le_bytes())?;
    w.write_all(&(natoms as i32).to_le_bytes())?;
    w.write_all(&4i32.to_le_bytes())?;

    // Unit-cell crystal record (OpenMM CHARMM convention: a, cos(gamma)=0, b, cos(beta)=0, cos(alpha)=0, c)
    let uc = [
        box_lengths_a[0],
        0.0f64,
        box_lengths_a[1],
        0.0f64,
        0.0f64,
        box_lengths_a[2],
    ];
    let coord_bytes = (natoms * 4) as i32;

    for fr in frames {
        w.write_all(&48i32.to_le_bytes())?;
        for val in &uc {
            w.write_all(&val.to_le_bytes())?;
        }
        w.write_all(&48i32.to_le_bytes())?;

        // X, Y, Z blocks
        for axis in 0..3 {
            w.write_all(&coord_bytes.to_le_bytes())?;
            for c in fr {
                w.write_all(&c[axis].to_le_bytes())?;
            }
            w.write_all(&coord_bytes.to_le_bytes())?;
        }
    }

    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::env;

    #[test]
    fn test_dcd_roundtrip_and_random_access() {
        let mut path = env::temp_dir();
        path.push("pandamap_test_openmm.dcd");
        let pstr = path.to_str().unwrap();

        let frames = vec![
            vec![[1.0, 2.0, 3.0], [4.5, -1.25, 0.5]],
            vec![[1.5, 2.5, 3.5], [4.0, -1.0, 0.75]],
            vec![[2.0, 3.0, 4.0], [3.5, -0.75, 1.0]],
        ];
        write_openmm_dcd(pstr, &frames, 100.0, [80.0, 80.0, 80.0]).unwrap();

        let mut r = DcdReader::open(pstr, 0.0).unwrap();
        assert_eq!(r.natoms, 2);
        assert_eq!(r.n_frames, 3);
        assert!(r.has_unit_cell);
        assert!((r.dt_ps - 100.0).abs() < 1e-2);

        let f0 = r.read_next_frame().unwrap().unwrap();
        assert_eq!(f0.frame_idx, 0);
        assert!((f0.coords_angstrom[0][0] - 1.0).abs() < 1e-5);
        assert!((f0.time_ps - 0.0).abs() < 1e-2);

        // O(1) seek directly to frame 2
        let f2 = r.read_frame(2).unwrap();
        assert_eq!(f2.frame_idx, 2);
        assert!((f2.coords_angstrom[1][2] - 1.0).abs() < 1e-5);
        assert!((f2.time_ps - 200.0).abs() < 1e-1);

        let _ = std::fs::remove_file(path);
    }
}
