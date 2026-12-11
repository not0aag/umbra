//! What one observer sees: contact times, magnitude, obscuration.
//!
//! The observer is projected into the fundamental plane as (ξ, η, ζ). The
//! Moon's shadow cones cut the plane parallel to the fundamental plane
//! through the observer in circles of radius
//!
//! ```text
//! L1 = l1 − ζ tan f1   (penumbra)      L2 = l2 − ζ tan f2   (umbra)
//! ```
//!
//! and the observer sits at distance Δ = √(u² + v²) from the axis, with
//! u = x − ξ, v = y − η. Partial phases begin and end when Δ = L1 (first
//! and fourth contact) and the total or annular phase when Δ = |L2|
//! (second and third). Maximum eclipse is the minimum of Δ.

use crate::Error;
use crate::besselian::{Besselian, Elements};
use crate::geo::Observer;
use crate::roots::{brent_min, brent_root, sign_changes};
use crate::time::Ut;

/// Observer coordinates in the fundamental plane at one instant.
#[derive(Debug, Clone, Copy)]
pub struct Projected {
    /// u = x − ξ
    pub u: f64,
    /// v = y − η
    pub v: f64,
    /// ζ, height of the observer above the fundamental plane (Earth radii)
    pub zeta: f64,
    /// Penumbral radius at the observer
    pub l1: f64,
    /// Umbral radius at the observer (negative: total)
    pub l2: f64,
    /// Sine of the Sun's altitude (geodetic horizon), ignoring refraction.
    pub sin_alt: f64,
    /// Local hour angle of the shadow axis, radians.
    pub hour_angle: f64,
}

impl Projected {
    /// Distance of the observer from the shadow axis, Earth radii.
    pub fn delta(&self) -> f64 {
        self.u.hypot(self.v)
    }
}

/// Projects an observer at element values `e`.
pub fn project(e: &Elements, obs: &Observer) -> Projected {
    let (rs, rc) = obs.rho_sin_cos();
    let h = e.mu + obs.lon_deg.to_radians();
    let (sh, ch) = h.sin_cos();
    let (sd, cd) = e.d.sin_cos();
    let xi = rc * sh;
    let eta = rs * cd - rc * ch * sd;
    let zeta = rs * sd + rc * ch * cd;
    let phi = obs.lat_deg.to_radians();
    Projected {
        u: e.x - xi,
        v: e.y - eta,
        zeta,
        l1: e.l1 - zeta * e.tan_f1,
        l2: e.l2 - zeta * e.tan_f2,
        sin_alt: phi.sin() * sd + phi.cos() * cd * ch,
        hour_angle: h,
    }
}

/// Local type of eclipse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum LocalKind {
    /// The Moon covers part of the Sun.
    Partial,
    /// The Moon covers the whole Sun.
    Total,
    /// The Moon is inside the Sun's disc, leaving a ring.
    Annular,
}

/// One event (contact or maximum).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Event {
    /// Universal Time of the event.
    pub ut: Ut,
    /// Sun's geometric altitude at the event, degrees.
    pub sun_altitude_deg: f64,
    /// Sun's azimuth, degrees east of north.
    pub sun_azimuth_deg: f64,
}

/// Everything an observer sees of one eclipse.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct Circumstances {
    /// The observer.
    pub observer: Observer,
    /// Partial, total or annular at this place.
    pub kind: LocalKind,
    /// First contact (partial eclipse begins).
    pub c1: Option<Event>,
    /// Second contact (total/annular phase begins).
    pub c2: Option<Event>,
    /// Maximum eclipse.
    pub max: Event,
    /// Third contact (total/annular phase ends).
    pub c3: Option<Event>,
    /// Fourth contact (partial eclipse ends).
    pub c4: Option<Event>,
    /// Fraction of the Sun's diameter covered at maximum.
    pub magnitude: f64,
    /// Fraction of the Sun's area covered at maximum.
    pub obscuration: f64,
    /// Apparent Moon/Sun diameter ratio at maximum.
    pub moon_sun_ratio: f64,
    /// Length of the total or annular phase, seconds.
    pub central_duration_s: Option<f64>,
}

impl Circumstances {
    /// True if the Sun is above the horizon at maximum eclipse.
    pub fn visible_at_max(&self) -> bool {
        self.max.sun_altitude_deg > 0.0
    }
}

fn event(b: &Besselian, obs: &Observer, t: f64) -> Event {
    let e = b.at(t);
    let p = project(&e, obs);
    let phi = obs.lat_deg.to_radians();
    let h = p.hour_angle;
    let az = (-(e.d.cos()) * h.sin()).atan2(e.d.sin() * phi.cos() - e.d.cos() * h.cos() * phi.sin());
    Event {
        ut: b.ut(t),
        sun_altitude_deg: p.sin_alt.clamp(-1.0, 1.0).asin().to_degrees(),
        sun_azimuth_deg: az.to_degrees().rem_euclid(360.0),
    }
}

/// Area of the Sun (radius 1) covered by a disc of radius `r` whose centre
/// is `s` solar radii away.
pub fn obscuration(r: f64, s: f64) -> f64 {
    if s >= 1.0 + r {
        return 0.0;
    }
    if s <= (r - 1.0).abs() {
        return if r >= 1.0 { 1.0 } else { r * r };
    }
    let a = ((s * s + 1.0 - r * r) / (2.0 * s)).clamp(-1.0, 1.0).acos();
    let b = ((s * s + r * r - 1.0) / (2.0 * s * r)).clamp(-1.0, 1.0).acos();
    let lens = a - a.sin() * a.cos() + r * r * (b - b.sin() * b.cos());
    lens / std::f64::consts::PI
}

/// Computes local circumstances, or `Ok(None)` if no part of the eclipse
/// touches this place (whether or not the Sun is up).
///
/// Contacts are reported even when the Sun is below the horizon; check
/// [`Event::sun_altitude_deg`].
///
/// # Errors
/// [`Error::Numerical`] if a root search fails.
pub fn circumstances(b: &Besselian, obs: &Observer) -> Result<Option<Circumstances>, Error> {
    let span = b.span_hours;
    let at = |t: f64| project(&b.at(t), obs);
    let (t_max, _) = brent_min(|t| at(t).delta(), -span, span, 1e-10);
    let pm = at(t_max);
    let dmin = pm.delta();
    if dmin >= pm.l1 {
        return Ok(None);
    }
    let tol = 1e-9; // hours, ~4 µs
    let penumbral = |t: f64| {
        let p = at(t);
        p.delta() - p.l1
    };
    let umbral = |t: f64| {
        let p = at(t);
        p.delta() - p.l2.abs()
    };
    let root_between = |f: &dyn Fn(f64) -> f64, a: f64, b: f64| -> Result<Option<f64>, Error> {
        let hits = sign_changes(f, a, b, ((b - a).abs() * 60.0).ceil().max(4.0) as usize);
        match hits.first() {
            Some(&(lo, hi)) => Ok(Some(brent_root(f, lo, hi, tol)?)),
            None => Ok(None),
        }
    };
    let c1 = root_between(&penumbral, -span, t_max)?;
    let c4 = root_between(&penumbral, t_max, span)?;
    let central = dmin < pm.l2.abs();
    let (c2, c3) = if central {
        (
            root_between(&umbral, -span, t_max)?,
            root_between(&umbral, t_max, span)?,
        )
    } else {
        (None, None)
    };
    let kind = match (central, pm.l2 < 0.0) {
        (false, _) => LocalKind::Partial,
        (true, true) => LocalKind::Total,
        (true, false) => LocalKind::Annular,
    };
    let ratio = (pm.l1 - pm.l2) / (pm.l1 + pm.l2);
    let sep = 2.0 * dmin / (pm.l1 + pm.l2);
    let ev = |t: Option<f64>| t.map(|t| event(b, obs, t));
    Ok(Some(Circumstances {
        observer: *obs,
        kind,
        c1: ev(c1),
        c2: ev(c2),
        max: event(b, obs, t_max),
        c3: ev(c3),
        c4: ev(c4),
        magnitude: (pm.l1 - dmin) / (pm.l1 + pm.l2),
        obscuration: obscuration(ratio, sep),
        moon_sun_ratio: ratio,
        central_duration_s: match (c2, c3) {
            (Some(a), Some(z)) => Some((z - a) * 3600.0),
            _ => None,
        },
    }))
}

/// The deepest eclipse actually seen from this place with the Sun above
/// the (geometric) horizon: the magnitude at maximum if the Sun is up then,
/// otherwise the larger magnitude at sunrise or sunset during the eclipse.
/// Zero if none of the eclipse is visible.
///
/// # Errors
/// As [`circumstances`].
pub fn visible_magnitude(b: &Besselian, obs: &Observer) -> Result<f64, Error> {
    let Some(c) = circumstances(b, obs)? else {
        return Ok(0.0);
    };
    if c.visible_at_max() {
        return Ok(c.magnitude);
    }
    let span = b.span_hours;
    let t_of = |e: Option<Event>, fallback: f64| e.map(|e| b.hours_from_ut(e.ut)).unwrap_or(fallback);
    let (t1, t4) = (t_of(c.c1, -span), t_of(c.c4, span));
    let mag_at = |t: f64| {
        let p = project(&b.at(t), obs);
        ((p.l1 - p.delta()) / (p.l1 + p.l2)).max(0.0)
    };
    let alt = |t: f64| project(&b.at(t), obs).sin_alt;
    let mut best = 0.0f64;
    for (lo, hi) in sign_changes(alt, t1, t4, ((t4 - t1) * 60.0).ceil().max(4.0) as usize) {
        let t = brent_root(alt, lo, hi, 1e-9)?;
        best = best.max(mag_at(t));
    }
    Ok(best)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn obscuration_limits() {
        assert_eq!(obscuration(1.0, 2.5), 0.0);
        assert_eq!(obscuration(1.05, 0.01), 1.0);
        assert!((obscuration(0.5, 0.1) - 0.25).abs() < 1e-15);
        // Equal discs offset by one radius: 2/3 − √3/(2π) ≈ 0.391.
        let expected = 2.0 / 3.0 - 3f64.sqrt() / (2.0 * std::f64::consts::PI);
        assert!((obscuration(1.0, 1.0) - expected).abs() < 1e-12);
        // Continuity at internal tangency.
        assert!((obscuration(0.9, 0.1 + 1e-9) - 0.81).abs() < 1e-6);
    }
}
