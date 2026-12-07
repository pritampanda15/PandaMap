//! Pure-Rust AMBER ASCII trajectory (`.mdcrd` / `.crd`) and restart (`.inpcrd` / `.rst7`)
//! coordinate readers.
//!
//! - `.mdcrd` / `.crd`: title line followed by fixed-width `10F8.3` coordinate blocks
//!   (auto-detects optional 3-float periodic box line after each frame).
//! - `.inpcrd` / `.rst7`: title line, `natoms [time_ps]` line, then `6F12.7` coordinates.

use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::Path;

use crate::amber_nc::DecodedCoordFrame;

fn parse_fixed_floats(line: &str, width: usize, out: &mut Vec<f32>) -> io::Result<()> {
    let bytes = line.trim_end_matches(&['\r', '\n'][..]).as_bytes();
    if bytes.is_empty() {
        return Ok(());
    }
    let mut pos = 0usize;
    while pos < bytes.len() {
        let end = (pos + width).min(bytes.len());
        let chunk = std::str::from_utf8(&bytes[pos..end])
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?
            .trim();
        if !chunk.is_empty() {
            let val: f32 = chunk.parse().map_err(|e| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("Invalid AMBER float '{}' ({})", chunk, e),
                )
            })?;
            out.push(val);
        }
        pos = end;
    }
    Ok(())
}

/// Read a single-frame AMBER ASCII restart/coordinate file (`.inpcrd` / `.rst7`).
pub fn read_amber_rst7<P: AsRef<Path>>(path: P, expected_natoms: usize) -> io::Result<DecodedCoordFrame> {
    let file = File::open(path.as_ref())?;
    let mut lines = BufReader::with_capacity(256 * 1024, file).lines();

    let _title = lines.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::UnexpectedEof, "Empty AMBER rst7/inpcrd file")
    })??;
    let header = lines.next().ok_or_else(|| {
        io::Error::new(io::ErrorKind::UnexpectedEof, "Missing natoms line in rst7/inpcrd")
    })??;
    let parts: Vec<&str> = header.split_whitespace().collect();
    if parts.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "Invalid natoms line in AMBER rst7/inpcrd",
        ));
    }
    let natoms: usize = parts[0].parse().map_err(|e| {
        io::Error::new(io::ErrorKind::InvalidData, format!("Invalid rst7 natoms: {}", e))
    })?;
    if expected_natoms > 0 && natoms != expected_natoms {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Atom count mismatch: topology has {} atoms but rst7 has {}",
                expected_natoms, natoms
            ),
        ));
    }
    let time_ps: f32 = parts.get(1).and_then(|s| s.parse().ok()).unwrap_or(0.0);

    let need = natoms * 3;
    let mut vals = Vec::with_capacity(need + 6);
    for line_res in lines {
        let line = line_res?;
        parse_fixed_floats(&line, 12, &mut vals)?;
        if vals.len() >= need {
            break;
        }
    }
    if vals.len() < need {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("Truncated AMBER rst7: expected {} coordinates, got {}", need, vals.len()),
        ));
    }
    let mut coords = Vec::with_capacity(natoms);
    for i in 0..natoms {
        coords.push([vals[3 * i], vals[3 * i + 1], vals[3 * i + 2]]);
    }
    Ok(DecodedCoordFrame {
        frame_idx: 0,
        step: 0,
        time_ps,
        coords_angstrom: coords,
    })
}

/// Streaming reader for AMBER ASCII trajectory files (`.mdcrd` / `.crd`).
pub struct AmberMdcrdReader {
    reader: BufReader<File>,
    natoms: usize,
    dt_ps: f32,
    has_box: Option<bool>,
    pending_line: Option<String>,
    frame_idx: usize,
}

impl AmberMdcrdReader {
    pub fn open<P: AsRef<Path>>(path: P, natoms: usize, dt_ps: f32) -> io::Result<Self> {
        let file = File::open(path.as_ref())?;
        let mut reader = BufReader::with_capacity(512 * 1024, file);
        let mut title = String::new();
        let n = reader.read_line(&mut title)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Empty AMBER mdcrd file",
            ));
        }
        Ok(Self {
            reader,
            natoms,
            dt_ps,
            has_box: None,
            pending_line: None,
            frame_idx: 0,
        })
    }

    fn next_line(&mut self) -> io::Result<Option<String>> {
        if let Some(l) = self.pending_line.take() {
            return Ok(Some(l));
        }
        let mut buf = String::new();
        let n = self.reader.read_line(&mut buf)?;
        if n == 0 {
            Ok(None)
        } else {
            Ok(Some(buf))
        }
    }

    pub fn read_next_frame(&mut self) -> io::Result<Option<DecodedCoordFrame>> {
        let need = self.natoms * 3;
        let mut vals = Vec::with_capacity(need + 10);

        while vals.len() < need {
            match self.next_line()? {
                Some(line) => {
                    if line.trim().is_empty() {
                        continue;
                    }
                    parse_fixed_floats(&line, 8, &mut vals)?;
                }
                None => {
                    if vals.is_empty() {
                        return Ok(None);
                    }
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        format!(
                            "Truncated AMBER mdcrd frame {}: got {} of {} floats",
                            self.frame_idx,
                            vals.len(),
                            need
                        ),
                    ));
                }
            }
        }

        // Detect or consume optional 3-float periodic box line after frame coordinates
        if self.has_box.is_none() {
            if let Some(peek) = self.next_line()? {
                let mut probe = Vec::new();
                let is_box = parse_fixed_floats(&peek, 8, &mut probe).is_ok()
                    && probe.len() == 3
                    && self.natoms > 1;
                self.has_box = Some(is_box);
                if !is_box {
                    self.pending_line = Some(peek);
                }
            } else {
                self.has_box = Some(false);
            }
        } else if self.has_box == Some(true) {
            let _ = self.next_line()?;
        }

        let mut coords = Vec::with_capacity(self.natoms);
        for i in 0..self.natoms {
            coords.push([vals[3 * i], vals[3 * i + 1], vals[3 * i + 2]]);
        }
        let idx = self.frame_idx;
        self.frame_idx += 1;
        Ok(Some(DecodedCoordFrame {
            frame_idx: idx,
            step: idx as i32,
            time_ps: idx as f32 * self.dt_ps,
            coords_angstrom: coords,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn amber_mdcrd_with_box_and_rst7_roundtrip() {
        let tmp = std::env::temp_dir().join("pandamap_test_amber.mdcrd");
        {
            let mut f = File::create(&tmp).unwrap();
            writeln!(f, "PandaMap mdcrd test").unwrap();
            // Frame 0: 4 atoms = 12 floats (10 on line 1, 2 on line 2) + 3-float box line
            writeln!(
                f,
                "   1.000   2.000   3.000   4.000   5.000   6.000   7.000   8.000   9.000  10.000"
            )
            .unwrap();
            writeln!(f, "  11.000  12.000").unwrap();
            writeln!(f, "  50.000  50.000  50.000").unwrap();
            // Frame 1
            writeln!(
                f,
                "   1.500   2.500   3.500   4.500   5.500   6.500   7.500   8.500   9.500  10.500"
            )
            .unwrap();
            writeln!(f, "  11.500  12.500").unwrap();
            writeln!(f, "  50.100  50.100  50.100").unwrap();
        }
        let mut r = AmberMdcrdReader::open(&tmp, 4, 10.0).unwrap();
        let f0 = r.read_next_frame().unwrap().unwrap();
        assert_eq!(f0.frame_idx, 0);
        assert!((f0.coords_angstrom[3][2] - 12.0).abs() < 1e-4);
        let f1 = r.read_next_frame().unwrap().unwrap();
        assert_eq!(f1.frame_idx, 1);
        assert!((f1.time_ps - 10.0).abs() < 1e-4);
        assert!((f1.coords_angstrom[0][0] - 1.5).abs() < 1e-4);
        assert!(r.read_next_frame().unwrap().is_none());
        let _ = std::fs::remove_file(&tmp);

        let rst = std::env::temp_dir().join("pandamap_test_amber.rst7");
        {
            let mut f = File::create(&rst).unwrap();
            writeln!(f, "PandaMap rst7 test").unwrap();
            writeln!(f, "     2  250.500").unwrap();
            writeln!(
                f,
                "   1.1000000   2.2000000   3.3000000   4.4000000   5.5000000   6.6000000"
            )
            .unwrap();
        }
        let rf = read_amber_rst7(&rst, 2).unwrap();
        assert!((rf.time_ps - 250.5).abs() < 1e-3);
        assert!((rf.coords_angstrom[1][2] - 6.6).abs() < 1e-4);
        let _ = std::fs::remove_file(&rst);
    }
}
