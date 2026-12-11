//! A reader (and a small trimming writer) for JPL SPK ephemeris files.
//!
//! SPK files are NAIF "Double precision Array Files" (DAF). The layout used
//! here follows NAIF's *DAF Required Reading* and *SPK Required Reading*:
//!
//! * Records are 1024 bytes. Record 1 is the **file record**: an ID word
//!   (`"DAF/SPK "`), the summary sizes `ND`/`NI`, pointers to the first and
//!   last summary records, and a byte-order tag (`"LTL-IEEE"` / `"BIG-IEEE"`).
//! * **Summary records** form a doubly linked list. Each holds up to
//!   `125 / SS` segment summaries, `SS = ND + (NI + 1) / 2` doubles. For SPK,
//!   `ND = 2` (start/end epoch) and `NI = 6` (target, centre, frame, type,
//!   first and last word address of the segment data).
//! * Addresses are 1-based indices of 8-byte words.
//!
//! Only **type 2** segments (Chebyshev polynomials for position) are
//! supported; that is what the JPL DE4xx planetary ephemerides use.
//!
//! The file is treated as untrusted input: every address and count is
//! bounds-checked before it is used, so a truncated or hostile file yields an
//! [`Error::Ephemeris`] instead of a panic.

use std::path::Path;

use crate::Error;

const RECORD_BYTES: usize = 1024;
const WORD: usize = 8;

/// Byte order of the numeric data in a DAF.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Endian {
    Little,
    Big,
}

/// One type-2 SPK segment: a body's position relative to a centre body.
#[derive(Debug, Clone)]
pub struct Segment {
    /// NAIF ID of the target body (e.g. 301 = Moon).
    pub target: i32,
    /// NAIF ID of the centre body (e.g. 3 = Earth–Moon barycentre).
    pub center: i32,
    /// Reference frame code (1 = J2000/ICRF in DE files).
    pub frame: i32,
    /// First epoch covered, TDB seconds past J2000.
    pub start: f64,
    /// Last epoch covered, TDB seconds past J2000.
    pub end: f64,
    init: f64,
    interval: f64,
    rsize: usize,
    /// Coefficient records, `rsize` doubles each: MID, RADIUS, X…, Y…, Z….
    records: Vec<f64>,
}

impl Segment {
    fn n_records(&self) -> usize {
        self.records.len() / self.rsize
    }

    fn n_coeffs(&self) -> usize {
        (self.rsize - 2) / 3
    }

    /// Position (km) and velocity (km/s) at `et` (TDB seconds past J2000).
    ///
    /// # Errors
    /// [`Error::OutOfRange`] if `et` is outside the segment.
    pub fn state(&self, et: f64) -> Result<([f64; 3], [f64; 3]), Error> {
        if !(self.start..=self.end).contains(&et) {
            return Err(Error::OutOfRange(format!(
                "epoch {et:.0} s is outside SPK segment {}→{} ({:.0}..{:.0})",
                self.center, self.target, self.start, self.end
            )));
        }
        let idx = (((et - self.init) / self.interval).floor().max(0.0) as usize).min(self.n_records() - 1);
        let rec = &self.records[idx * self.rsize..(idx + 1) * self.rsize];
        let (mid, radius) = (rec[0], rec[1]);
        let s = (et - mid) / radius;
        let n = self.n_coeffs();
        let mut pos = [0.0; 3];
        let mut vel = [0.0; 3];
        for axis in 0..3 {
            let c = &rec[2 + axis * n..2 + (axis + 1) * n];
            let (p, dp) = chebyshev_with_derivative(c, s);
            pos[axis] = p;
            vel[axis] = dp / radius;
        }
        Ok((pos, vel))
    }
}

/// Evaluates Σ cₖ Tₖ(s) and its derivative with respect to `s` using the
/// Clenshaw recurrence (numerically stable; avoids forming each Tₖ).
pub fn chebyshev_with_derivative(c: &[f64], s: f64) -> (f64, f64) {
    // Value: b_k = c_k + 2 s b_{k+1} - b_{k+2}; f = c_0 + s b_1 - b_2.
    // Derivative via the recurrence for d/ds of the same sum.
    let (mut b1, mut b2) = (0.0, 0.0);
    let (mut d1, mut d2) = (0.0, 0.0);
    for &ck in c.iter().skip(1).rev() {
        let b0 = ck + 2.0 * s * b1 - b2;
        let d0 = 2.0 * b1 + 2.0 * s * d1 - d2;
        b2 = b1;
        b1 = b0;
        d2 = d1;
        d1 = d0;
    }
    let first = c.first().copied().unwrap_or(0.0);
    (first + s * b1 - b2, b1 + s * d1 - d2)
}

/// An SPK file loaded into memory.
#[derive(Debug, Clone)]
pub struct Spk {
    segments: Vec<Segment>,
}

impl Spk {
    /// Reads an SPK file from disk.
    ///
    /// # Errors
    /// I/O failures, or [`Error::Ephemeris`] if the file is not a valid
    /// type-2 SPK.
    pub fn open(path: impl AsRef<Path>) -> Result<Spk, Error> {
        let path = path.as_ref();
        let bytes = std::fs::read(path).map_err(|e| Error::Io(format!("{}: {e}", path.display())))?;
        Spk::from_bytes(&bytes)
    }

    /// Parses an SPK file already in memory.
    ///
    /// # Errors
    /// [`Error::Ephemeris`] describing the first structural problem found.
    pub fn from_bytes(bytes: &[u8]) -> Result<Spk, Error> {
        let bad = |m: &str| Error::Ephemeris(m.to_string());
        if bytes.len() < RECORD_BYTES {
            return Err(bad("file is shorter than one DAF record"));
        }
        if &bytes[0..7] != b"DAF/SPK" && &bytes[0..8] != b"NAIF/DAF" {
            return Err(bad("not an SPK file (missing DAF/SPK identifier)"));
        }
        let endian = match &bytes[88..96] {
            b"LTL-IEEE" => Endian::Little,
            b"BIG-IEEE" => Endian::Big,
            _ => {
                return Err(bad(
                    "unknown or missing binary format tag (expected LTL-IEEE or BIG-IEEE)",
                ));
            }
        };
        let r = Reader { bytes, endian };
        let nd = r.i32_at(8)?;
        let ni = r.i32_at(12)?;
        if nd != 2 || ni != 6 {
            return Err(bad(&format!("SPK summary format ND={nd}, NI={ni}; expected 2 and 6")));
        }
        let summary_words = 5; // ND + (NI + 1) / 2
        let mut next = r.i32_at(76)?;
        let mut segments = Vec::new();
        let mut visited = 0;
        while next > 0 {
            visited += 1;
            if visited > 100_000 {
                return Err(bad("summary record chain does not terminate"));
            }
            let base = (next as usize - 1) * RECORD_BYTES;
            let ctrl = r.f64s(base, 3)?;
            let nsum = ctrl[2];
            if !(0.0..=25.0).contains(&nsum) {
                return Err(bad("corrupt summary count"));
            }
            for i in 0..nsum as usize {
                let off = base + (3 + i * summary_words) * WORD;
                let d = r.f64s(off, 2)?;
                let ints: Vec<i32> = (0..6)
                    .map(|k| r.i32_at(off + 2 * WORD + 4 * k))
                    .collect::<Result<_, _>>()?;
                let (target, center, frame, kind, start_addr, end_addr) =
                    (ints[0], ints[1], ints[2], ints[3], ints[4], ints[5]);
                if kind != 2 {
                    // Other segment types are skipped, not rejected, so files
                    // that mix types still load; lookups simply won't find them.
                    continue;
                }
                segments.push(read_type2(&r, target, center, frame, d[0], d[1], start_addr, end_addr)?);
            }
            next = ctrl[0] as i32;
        }
        if segments.is_empty() {
            return Err(bad("no type-2 segments found"));
        }
        Ok(Spk { segments })
    }

    /// All loaded segments.
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// Finds the segment for `target` relative to `center` covering `et`.
    ///
    /// # Errors
    /// [`Error::OutOfRange`] if no segment covers the epoch.
    pub fn segment(&self, target: i32, center: i32, et: f64) -> Result<&Segment, Error> {
        self.segments
            .iter()
            .find(|s| s.target == target && s.center == center && (s.start..=s.end).contains(&et))
            .ok_or_else(|| {
                Error::OutOfRange(format!(
                    "no ephemeris data for body {target} relative to {center} at {:.1} days from J2000",
                    et / 86_400.0
                ))
            })
    }

    /// Position (km) and velocity (km/s) of `target` relative to `center`.
    ///
    /// # Errors
    /// See [`Spk::segment`].
    pub fn state(&self, target: i32, center: i32, et: f64) -> Result<([f64; 3], [f64; 3]), Error> {
        self.segment(target, center, et)?.state(et)
    }

    /// Writes a new little-endian SPK containing only the Chebyshev records
    /// of the listed (target, centre) pairs that overlap `[from, to]`.
    /// Used to make small test fixtures out of full DE files.
    ///
    /// # Errors
    /// [`Error::OutOfRange`] if a requested pair has no data in the window.
    pub fn trimmed(&self, pairs: &[(i32, i32)], from: f64, to: f64) -> Result<Vec<u8>, Error> {
        let mut picked: Vec<Segment> = Vec::new();
        for &(target, center) in pairs {
            let seg = self.segment(target, center, from)?;
            let n = seg.n_records();
            let first = (((from - seg.init) / seg.interval).floor().max(0.0) as usize).min(n - 1);
            let last = (((to - seg.init) / seg.interval).floor().max(0.0) as usize).min(n - 1);
            let init = seg.init + first as f64 * seg.interval;
            picked.push(Segment {
                start: init.max(seg.start),
                end: (init + (last - first + 1) as f64 * seg.interval).min(seg.end),
                init,
                records: seg.records[first * seg.rsize..(last + 1) * seg.rsize].to_vec(),
                ..seg.clone()
            });
        }
        Ok(write_spk(&picked))
    }
}

#[allow(clippy::too_many_arguments)]
fn read_type2(
    r: &Reader<'_>,
    target: i32,
    center: i32,
    frame: i32,
    start: f64,
    end: f64,
    start_addr: i32,
    end_addr: i32,
) -> Result<Segment, Error> {
    let bad = |m: &str| Error::Ephemeris(format!("segment {center}->{target}: {m}"));
    if start_addr < 1 || end_addr < start_addr + 4 {
        return Err(bad("invalid data addresses"));
    }
    let (a, b) = (start_addr as usize, end_addr as usize);
    // The last four words: INIT, INTLEN, RSIZE, N.
    let tail = r.f64s((b - 4) * WORD, 4)?;
    let (init, interval, rsize, n) = (tail[0], tail[1], tail[2], tail[3]);
    let finite = tail.iter().all(|v| v.is_finite());
    if !finite || interval <= 0.0 || !(5.0..=1000.0).contains(&rsize) || n < 1.0 || (rsize - 2.0) % 3.0 != 0.0 {
        return Err(bad("invalid directory (INTLEN/RSIZE/N)"));
    }
    let (rsize, n) = (rsize as usize, n as usize);
    let words = rsize.checked_mul(n).ok_or_else(|| bad("record count overflow"))?;
    if a - 1 + words > b - 4 {
        return Err(bad("records extend past segment end"));
    }
    let records = r.f64s((a - 1) * WORD, words)?;
    if !start.is_finite() || !end.is_finite() || end < start {
        return Err(bad("invalid coverage interval"));
    }
    Ok(Segment {
        target,
        center,
        frame,
        start,
        end,
        init,
        interval,
        rsize,
        records,
    })
}

struct Reader<'a> {
    bytes: &'a [u8],
    endian: Endian,
}

impl Reader<'_> {
    fn slice(&self, off: usize, len: usize) -> Result<&[u8], Error> {
        off.checked_add(len)
            .and_then(|end| self.bytes.get(off..end))
            .ok_or_else(|| Error::Ephemeris(format!("read past end of file at byte {off}")))
    }

    fn i32_at(&self, off: usize) -> Result<i32, Error> {
        let b: [u8; 4] = self
            .slice(off, 4)?
            .try_into()
            .map_err(|_| Error::Ephemeris("short read".into()))?;
        Ok(match self.endian {
            Endian::Little => i32::from_le_bytes(b),
            Endian::Big => i32::from_be_bytes(b),
        })
    }

    fn f64s(&self, off: usize, count: usize) -> Result<Vec<f64>, Error> {
        let len = count
            .checked_mul(WORD)
            .ok_or_else(|| Error::Ephemeris("size overflow".into()))?;
        Ok(self
            .slice(off, len)?
            .chunks_exact(WORD)
            .map(|c| {
                let mut b = [0u8; 8];
                b.copy_from_slice(c);
                match self.endian {
                    Endian::Little => f64::from_le_bytes(b),
                    Endian::Big => f64::from_be_bytes(b),
                }
            })
            .collect())
    }
}

/// Serialises segments as a minimal little-endian DAF/SPK file:
/// file record, one summary record, one name record, then data.
fn write_spk(segments: &[Segment]) -> Vec<u8> {
    let mut out = vec![0u8; RECORD_BYTES * 3];
    out[0..8].copy_from_slice(b"DAF/SPK ");
    out[8..12].copy_from_slice(&2i32.to_le_bytes());
    out[12..16].copy_from_slice(&6i32.to_le_bytes());
    let name = b"umbra trimmed fixture (data: JPL DE)";
    out[16..16 + name.len()].copy_from_slice(name);
    out[16 + name.len()..76].fill(b' ');
    out[76..80].copy_from_slice(&2i32.to_le_bytes()); // FWARD
    out[80..84].copy_from_slice(&2i32.to_le_bytes()); // BWARD
    out[88..96].copy_from_slice(b"LTL-IEEE");
    // FTP validation string (NAIF uses it to detect ASCII-mode transfers).
    let ftp = b"FTPSTR:\r:\n:\r\n:\r\x00:\x81:\x10\xce:ENDFTP";
    out[699..699 + ftp.len()].copy_from_slice(ftp);

    let mut summaries = Vec::new();
    let mut data: Vec<f64> = Vec::new();
    let data_start_word = 3 * RECORD_BYTES / WORD + 1;
    for s in segments {
        let start_addr = data_start_word + data.len();
        data.extend_from_slice(&s.records);
        data.extend_from_slice(&[s.init, s.interval, s.rsize as f64, s.n_records() as f64]);
        let end_addr = data_start_word + data.len() - 1;
        summaries.push((s, start_addr as i32, end_addr as i32));
    }
    let free = (data_start_word + data.len()) as i32;
    out[84..88].copy_from_slice(&free.to_le_bytes());

    let srec = RECORD_BYTES;
    let put_f64 = |out: &mut Vec<u8>, off: usize, v: f64| out[off..off + 8].copy_from_slice(&v.to_le_bytes());
    put_f64(&mut out, srec, 0.0);
    put_f64(&mut out, srec + 8, 0.0);
    put_f64(&mut out, srec + 16, summaries.len() as f64);
    for (i, (s, a, b)) in summaries.iter().enumerate() {
        let off = srec + (3 + i * 5) * WORD;
        put_f64(&mut out, off, s.start);
        put_f64(&mut out, off + 8, s.end);
        for (k, v) in [s.target, s.center, s.frame, 2, *a, *b].into_iter().enumerate() {
            out[off + 16 + 4 * k..off + 20 + 4 * k].copy_from_slice(&v.to_le_bytes());
        }
    }
    out[2 * RECORD_BYTES..3 * RECORD_BYTES].fill(b' ');
    for v in data {
        out.extend_from_slice(&v.to_le_bytes());
    }
    let pad = (RECORD_BYTES - out.len() % RECORD_BYTES) % RECORD_BYTES;
    out.extend(std::iter::repeat_n(0u8, pad));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chebyshev_matches_direct_sum() {
        let c = [0.3, -1.2, 0.5, 2.0, -0.7];
        for &s in &[-1.0f64, -0.4, 0.0, 0.33, 1.0] {
            // T0..T4 and derivatives written out.
            let t = [
                1.0,
                s,
                2.0 * s * s - 1.0,
                4.0 * s.powi(3) - 3.0 * s,
                8.0 * s.powi(4) - 8.0 * s * s + 1.0,
            ];
            let dt = [0.0, 1.0, 4.0 * s, 12.0 * s * s - 3.0, 32.0 * s.powi(3) - 16.0 * s];
            let f: f64 = c.iter().zip(t).map(|(a, b)| a * b).sum();
            let df: f64 = c.iter().zip(dt).map(|(a, b)| a * b).sum();
            let (gf, gdf) = chebyshev_with_derivative(&c, s);
            assert!((f - gf).abs() < 1e-13 && (df - gdf).abs() < 1e-12, "s={s}");
        }
    }

    #[test]
    fn rejects_garbage_without_panicking() {
        assert!(Spk::from_bytes(b"short").is_err());
        let mut junk = vec![0u8; 4096];
        assert!(Spk::from_bytes(&junk).is_err());
        junk[0..8].copy_from_slice(b"DAF/SPK ");
        junk[88..96].copy_from_slice(b"LTL-IEEE");
        junk[8..12].copy_from_slice(&2i32.to_le_bytes());
        junk[12..16].copy_from_slice(&6i32.to_le_bytes());
        junk[76..80].copy_from_slice(&9999i32.to_le_bytes()); // summary record past EOF
        assert!(Spk::from_bytes(&junk).is_err());
    }

    #[test]
    fn round_trip_through_writer() {
        // Two synthetic records of a degree-2 Chebyshev series.
        let rsize = 2 + 3 * 3;
        let mut records = Vec::new();
        for (mid, base) in [(50.0, 1.0), (150.0, 2.0)] {
            records.extend_from_slice(&[mid, 50.0]);
            for axis in 0..3 {
                records.extend_from_slice(&[base + axis as f64, 0.5, 0.25]);
            }
        }
        let seg = Segment {
            target: 301,
            center: 3,
            frame: 1,
            start: 0.0,
            end: 200.0,
            init: 0.0,
            interval: 100.0,
            rsize,
            records,
        };
        let spk = Spk { segments: vec![seg] };
        let bytes = spk.trimmed(&[(301, 3)], 120.0, 180.0).unwrap();
        let back = Spk::from_bytes(&bytes).unwrap();
        let (p, _) = back.state(301, 3, 150.0).unwrap();
        // s = 0 → c0 - c2.
        assert!((p[0] - (2.0 - 0.25)).abs() < 1e-12);
        assert!(back.state(301, 3, 50.0).is_err(), "trimmed away");
    }
}
