//! Finding every solar eclipse in a date range.
//!
//! In the shadow-axis frame, x(t) is the Moon's east offset from the line
//! to the Sun. It passes through zero once per synodic month near new
//! moon (the Moon on the Sun's side, so the penumbral radius `l1` is
//! about +0.54) and once near full moon (Moon behind the Earth, `l1` ≈ 0).
//! Each new-moon zero is refined with Brent's method; there is an eclipse
//! if the axis then passes within 1 + l1 Earth radii of the centre.

use crate::Error;
use crate::besselian::{Besselian, FitOptions, instantaneous};
use crate::ephemeris::Ephemeris;
use crate::path::{Greatest, greatest};
use crate::roots::brent_root;
use crate::time::{DeltaT, Tt, Ut};

/// One eclipse found by [`eclipses_between`].
#[derive(Debug, Clone, serde::Serialize)]
pub struct Found {
    /// Summary at greatest eclipse.
    pub greatest: Greatest,
    /// The fitted elements, for local circumstances and paths.
    #[serde(skip)]
    pub besselian: Besselian,
}

/// Half-width of the fit window around greatest eclipse, hours. The
/// penumbra is on the Earth for at most ~6.3 h, so ±4 h covers it.
pub const SPAN_HOURS: f64 = 4.0;

/// Fits elements around the eclipse nearest to `around` (within ±2 days),
/// or reports that there is none.
///
/// # Errors
/// [`Error::NoEclipse`] if no eclipse is that close; ephemeris errors.
pub fn eclipse_near(eph: &Ephemeris, around: Ut, delta_t: DeltaT, options: FitOptions) -> Result<Found, Error> {
    let dt = delta_t.seconds_at(around);
    let from = Ut(around.0 - 2.0);
    let to = Ut(around.0 + 2.0);
    let found = scan(eph, from.to_tt(dt), to.to_tt(dt), delta_t, options)?;
    found
        .into_iter()
        .min_by(|a, b| {
            (a.greatest.ut.0 - around.0)
                .abs()
                .total_cmp(&(b.greatest.ut.0 - around.0).abs())
        })
        .ok_or_else(|| Error::NoEclipse(format!("no solar eclipse within two days of {around}")))
}

/// All solar eclipses with greatest eclipse between `from` and `to`.
///
/// # Errors
/// [`Error::OutOfRange`] if the range leaves the ephemeris; numerical
/// failures.
pub fn eclipses_between(eph: &Ephemeris, from: Ut, to: Ut, delta_t: DeltaT) -> Result<Vec<Found>, Error> {
    if to.0 <= from.0 {
        return Err(Error::InvalidInput("the end date must be after the start date".into()));
    }
    let dt = delta_t.seconds_at(from);
    let all = scan(eph, from.to_tt(dt), to.to_tt(dt), delta_t, FitOptions::default())?;
    Ok(all
        .into_iter()
        .filter(|f| f.greatest.ut.0 >= from.0 && f.greatest.ut.0 < to.0)
        .collect())
}

fn scan(eph: &Ephemeris, from: Tt, to: Tt, delta_t: DeltaT, options: FitOptions) -> Result<Vec<Found>, Error> {
    let (lo, hi) = eph.coverage();
    // Keep the ±SPAN_HOURS fit window inside the file.
    let margin = SPAN_HOURS / 24.0 + 0.01;
    if from.0 < lo.0 + margin || to.0 > hi.0 - margin {
        return Err(Error::OutOfRange(format!(
            "the ephemeris covers {} to {}",
            lo.to_ut(69.0),
            hi.to_ut(69.0)
        )));
    }
    let x_at = |jd: f64| -> Result<(f64, f64, f64), Error> {
        let tt = Tt(jd);
        let e = instantaneous(&eph.sun_moon(tt, tt.to_ut(69.0))?);
        Ok((e.x, e.y, e.l1))
    };
    let step = 0.5; // days; x changes sign twice a month
    let mut out = Vec::new();
    let mut a = from.0;
    let (mut xa, _, _) = x_at(a)?;
    while a < to.0 {
        let b = (a + step).min(to.0);
        let (xb, _, l1b) = x_at(b)?;
        if xa < 0.0 && xb >= 0.0 && l1b > 0.3 {
            // Errors inside the closure become NaN, which brent rejects.
            let root = brent_root(|jd| x_at(jd).map(|v| v.0).unwrap_or(f64::NAN), a, b, 1e-7)?;
            let (_, y, l1) = x_at(root)?;
            if y.abs() < 1.0 + l1 + 0.05 {
                // Fit once around the conjunction, then again around the
                // whole TT hour nearest greatest eclipse, as NASA does, so
                // the window is centred and the elements are comparable.
                let first = Besselian::fit_with(eph, Tt((root * 24.0).round() / 24.0), delta_t, SPAN_HOURS, options)?;
                let t_ge = greatest(&first)?.tt;
                let t0 = Tt((t_ge.0 * 24.0).round() / 24.0);
                let bes = Besselian::fit_with(eph, t0, delta_t, SPAN_HOURS, options)?;
                let g = greatest(&bes)?;
                let e = bes.at(g.t);
                if g.gamma.abs() < 1.0 + e.l1 {
                    out.push(Found {
                        greatest: g,
                        besselian: bes,
                    });
                }
            }
        }
        a = b;
        xa = xb;
    }
    Ok(out)
}
