//! Time scales, calendar conversion and ΔT.
//!
//! Ephemerides are indexed by dynamical time (TT/TDB); observers live in
//! Universal Time. Mixing the two silently is the most common way to get an
//! eclipse wrong by a minute, so the two scales are separate types here.
//!
//! * [`Tt`]: Terrestrial Time as a Julian date. TDB differs from TT by less
//!   than 2 ms, which moves a shadow by under 2 m, so the ephemeris is read
//!   with TT directly (see `docs/METHODOLOGY.md`).
//! * [`Ut`]: Universal Time (UT1) as a Julian date.
//! * [`DeltaT`]: how to get ΔT = TT − UT1.

use std::fmt;

use crate::Error;

/// Julian date of the J2000.0 epoch (2000-01-01 12:00 TT).
pub const J2000: f64 = 2_451_545.0;
/// Days per Julian century.
pub const DAYS_PER_CENTURY: f64 = 36_525.0;
/// Seconds per day.
pub const SECONDS_PER_DAY: f64 = 86_400.0;

/// An instant in Terrestrial Time, stored as a Julian date.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, serde::Serialize)]
pub struct Tt(pub f64);

/// An instant in Universal Time (UT1), stored as a Julian date.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Ut(pub f64);

impl Tt {
    /// Seconds since J2000.0, the time argument of JPL SPK files.
    pub fn seconds_since_j2000(self) -> f64 {
        (self.0 - J2000) * SECONDS_PER_DAY
    }

    /// Julian centuries since J2000.0.
    pub fn centuries_since_j2000(self) -> f64 {
        (self.0 - J2000) / DAYS_PER_CENTURY
    }

    /// Shift by a number of hours.
    pub fn plus_hours(self, hours: f64) -> Tt {
        Tt(self.0 + hours / 24.0)
    }

    /// Convert to UT1 given ΔT in seconds.
    pub fn to_ut(self, delta_t_seconds: f64) -> Ut {
        Ut(self.0 - delta_t_seconds / SECONDS_PER_DAY)
    }
}

impl Ut {
    /// Convert to TT given ΔT in seconds.
    pub fn to_tt(self, delta_t_seconds: f64) -> Tt {
        Tt(self.0 + delta_t_seconds / SECONDS_PER_DAY)
    }

    /// Parse an ISO-8601-like UTC string: `YYYY-MM-DD`, `YYYY-MM-DDTHH:MM`,
    /// or `YYYY-MM-DDTHH:MM:SS(.fff)`, optionally ending in `Z`.
    /// A space may replace the `T`. UTC and UT1 differ by < 0.9 s and are
    /// treated as equal; see the methodology notes.
    ///
    /// ```
    /// let t = umbra::time::Ut::parse("2024-04-08T18:17:18.3Z")?;
    /// assert_eq!(t.to_string(), "2024-04-08 18:17:18.3");
    /// # Ok::<(), umbra::Error>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`Error::InvalidInput`] for malformed strings or impossible dates.
    pub fn parse(s: &str) -> Result<Ut, Error> {
        let bad = || Error::InvalidInput(format!("cannot parse time {s:?}; expected YYYY-MM-DD[THH:MM[:SS]]"));
        let s = s.trim().trim_end_matches('Z');
        let (date, time) = match s.split_once(['T', ' ']) {
            Some((d, t)) => (d, Some(t)),
            None => (s, None),
        };
        let mut dp = date.split('-');
        let year: i32 = dp.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
        let month: u32 = dp.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
        let day: u32 = dp.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
        if dp.next().is_some() {
            return Err(bad());
        }
        let (mut h, mut m, mut sec) = (0u32, 0u32, 0.0f64);
        if let Some(t) = time {
            let mut tp = t.split(':');
            h = tp.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
            m = tp.next().ok_or_else(bad)?.parse().map_err(|_| bad())?;
            if let Some(ss) = tp.next() {
                sec = ss.parse().map_err(|_| bad())?;
            }
            if tp.next().is_some() {
                return Err(bad());
            }
        }
        if h > 23 || m > 59 || !(0.0..61.0).contains(&sec) {
            return Err(bad());
        }
        let jd = julian_date(year, month, day)?;
        Ok(Ut(jd + (f64::from(h) + f64::from(m) / 60.0 + sec / 3600.0) / 24.0))
    }

    /// Fractional calendar year, used by the ΔT polynomials.
    pub fn decimal_year(self) -> f64 {
        let (y, mo, d, frac) = calendar(self.0);
        // Same convention as the NASA polynomials: y = year + (month - 0.5)/12,
        // refined with the day so the function is continuous.
        let days_in_month = 30.4375;
        f64::from(y) + (f64::from(mo) - 1.0 + (f64::from(d) - 1.0 + frac) / days_in_month) / 12.0
    }
}

impl serde::Serialize for Ut {
    /// Serialises as an ISO 8601 string with tenths of a second, e.g.
    /// `"2024-04-08T18:17:18.3Z"`.
    fn serialize<S: serde::Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(&format!("{}Z", self.to_string().replace(' ', "T")))
    }
}

impl fmt::Display for Ut {
    /// Formats as `YYYY-MM-DD HH:MM:SS.s` (tenths of a second, UT).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // Count tenths of a second from the preceding midnight in integers,
        // so rounding (59.96 s -> next minute) carries cleanly.
        let per_day = (SECONDS_PER_DAY * 10.0) as i64;
        let total = ((self.0 + 0.5) * SECONDS_PER_DAY * 10.0).round() as i64;
        let (day_number, total_tenths) = (total.div_euclid(per_day), total.rem_euclid(per_day) as u64);
        // Midday of that civil day, safely inside it.
        let (y, mo, d, _) = calendar(day_number as f64);
        let (hh, rem) = (total_tenths / 36_000, total_tenths % 36_000);
        let (mm, rem) = (rem / 600, rem % 600);
        write!(f, "{y:04}-{mo:02}-{d:02} {hh:02}:{mm:02}:{:02}.{}", rem / 10, rem % 10)
    }
}

/// Julian date at 0h of a proleptic Gregorian calendar date
/// (Meeus, *Astronomical Algorithms*, 2nd ed., ch. 7).
///
/// # Errors
/// [`Error::InvalidInput`] if the month or day is out of range.
pub fn julian_date(year: i32, month: u32, day: u32) -> Result<f64, Error> {
    let leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    let mdays = [31, if leap { 29 } else { 28 }, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
    if !(1..=12).contains(&month) || day == 0 || day > mdays[(month - 1) as usize] {
        return Err(Error::InvalidInput(format!(
            "no such date {year:04}-{month:02}-{day:02}"
        )));
    }
    let (y, m) = if month <= 2 {
        (year - 1, month + 12)
    } else {
        (year, month)
    };
    let a = y.div_euclid(100);
    let b = 2 - a + a.div_euclid(4);
    Ok(
        (365.25 * f64::from(y + 4716)).floor() + (30.6001 * f64::from(m + 1)).floor() + f64::from(day) + f64::from(b)
            - 1524.5,
    )
}

/// Inverse of [`julian_date`]: returns (year, month, day, fraction of day).
pub fn calendar(jd: f64) -> (i32, u32, u32, f64) {
    let jd = jd + 0.5;
    let z = jd.floor();
    let f = jd - z;
    let alpha = ((z - 1_867_216.25) / 36_524.25).floor();
    let a = z + 1.0 + alpha - (alpha / 4.0).floor();
    let b = a + 1524.0;
    let c = ((b - 122.1) / 365.25).floor();
    let d = (365.25 * c).floor();
    let e = ((b - d) / 30.6001).floor();
    let day = (b - d - (30.6001 * e).floor()) as u32;
    let month = if e < 14.0 { e - 1.0 } else { e - 13.0 } as u32;
    let year = if month > 2 { c - 4716.0 } else { c - 4715.0 } as i32;
    (year, month, day, f)
}

/// How ΔT = TT − UT1 is obtained.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DeltaT {
    /// Espenak & Meeus (2006) polynomial expressions, as published by NASA
    /// GSFC for the Five Millennium Canon. Valid here for 1900–2150.
    Model,
    /// A fixed value in seconds (use this to reproduce a published table
    /// that states the ΔT it assumed).
    Fixed(f64),
}

impl DeltaT {
    /// ΔT in seconds at the given (approximate) instant.
    pub fn seconds_at(self, t: Ut) -> f64 {
        match self {
            DeltaT::Fixed(s) => s,
            DeltaT::Model => espenak_meeus(t.decimal_year()),
        }
    }
}

/// Espenak–Meeus ΔT polynomials (seconds) for 1900 ≤ y. Source:
/// <https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html>. The small
/// correction for the lunar secular acceleration that the page applies to
/// the Canon's ELP-2000/82 ephemeris is *not* applied here because this
/// crate uses JPL DE ephemerides (effect < 0.15 s before 2050).
pub fn espenak_meeus(y: f64) -> f64 {
    if y < 1920.0 {
        let t = y - 1900.0;
        -2.79 + 1.494119 * t - 0.0598939 * t.powi(2) + 0.0061966 * t.powi(3) - 0.000197 * t.powi(4)
    } else if y < 1941.0 {
        let t = y - 1920.0;
        21.20 + 0.84493 * t - 0.076100 * t.powi(2) + 0.0020936 * t.powi(3)
    } else if y < 1961.0 {
        let t = y - 1950.0;
        29.07 + 0.407 * t - t.powi(2) / 233.0 + t.powi(3) / 2547.0
    } else if y < 1986.0 {
        let t = y - 1975.0;
        45.45 + 1.067 * t - t.powi(2) / 260.0 - t.powi(3) / 718.0
    } else if y < 2005.0 {
        let t = y - 2000.0;
        63.86 + 0.3345 * t - 0.060374 * t.powi(2)
            + 0.0017275 * t.powi(3)
            + 0.000651814 * t.powi(4)
            + 0.00002373599 * t.powi(5)
    } else if y < 2050.0 {
        let t = y - 2000.0;
        62.92 + 0.32217 * t + 0.005589 * t.powi(2)
    } else if y < 2150.0 {
        -20.0 + 32.0 * ((y - 1820.0) / 100.0).powi(2) - 0.5628 * (2150.0 - y)
    } else {
        -20.0 + 32.0 * ((y - 1820.0) / 100.0).powi(2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meeus_examples() {
        // Meeus ex. 7.a: 1957 Oct 4.81 = JD 2436116.31
        let jd = julian_date(1957, 10, 4).unwrap() + 0.81;
        assert!((jd - 2_436_116.31).abs() < 1e-9);
        assert_eq!(julian_date(2000, 1, 1).unwrap() + 0.5, J2000);
        let (y, m, d, f) = calendar(2_436_116.31);
        assert_eq!((y, m, d), (1957, 10, 4));
        assert!((f - 0.81).abs() < 1e-9);
    }

    #[test]
    fn rejects_bad_dates() {
        assert!(julian_date(2023, 2, 29).is_err());
        assert!(julian_date(2024, 2, 29).is_ok());
        assert!(julian_date(2024, 13, 1).is_err());
        assert!(Ut::parse("2024-04-08T25:00").is_err());
        assert!(Ut::parse("yesterday").is_err());
        assert!(Ut::parse("2024-04-08-01").is_err());
    }

    #[test]
    fn display_rounds_and_carries() {
        let t = Ut::parse("2024-04-08T23:59:59.96").unwrap();
        assert_eq!(t.to_string(), "2024-04-09 00:00:00.0");
        let t = Ut::parse("2017-08-21 18:25:31.8").unwrap();
        assert_eq!(t.to_string(), "2017-08-21 18:25:31.8");
    }

    #[test]
    fn delta_t_matches_nasa_catalog_values() {
        // NASA's 2001–2100 catalog lists ΔT rounded to whole seconds, computed
        // with these polynomials: 2017-08-21 → 70 s, 2024-04-08 → 74 s,
        // 2026-08-12 → 75 s, 2027-08-02 → 76 s.
        for (date, expect) in [
            ("2017-08-21", 70.0),
            ("2024-04-08", 74.0),
            ("2026-08-12", 75.0),
            ("2027-08-02", 76.0),
        ] {
            let dt = DeltaT::Model.seconds_at(Ut::parse(date).unwrap());
            assert!((dt - expect).abs() <= 0.5, "{date}: {dt}");
        }
    }
}
