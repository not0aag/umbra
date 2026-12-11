//! The path of totality or annularity: greatest eclipse, central line and
//! northern and southern limits.
//!
//! **Central line.** The shadow axis meets the ellipsoid where a line hits
//! a flattened sphere. Stretching the z axis by 1/√(1 − e²) turns the
//! ellipsoid into a unit sphere, and the intersection becomes the formulae
//! of the *Explanatory Supplement to the Astronomical Almanac* (1992,
//! §8.3) with `y1 = y/ρ1`, `d1` the axis declination in stretched space.
//!
//! **Limits.** A place on the northern limit sees the umbra's edge just
//! touch it: there is an instant when Δ = |L2| and Δ − |L2| is at its
//! minimum. At a fixed instant those places are where the edge of the
//! umbra moves *along* itself relative to the ground. Parametrising the
//! edge by its position angle Q turns the search into a 1-D root in Q,
//! solved with Brent's method.

use crate::Error;
use crate::besselian::{Besselian, Elements};
use crate::geo::{E2, Observer, geodetic_from_reduced};
use crate::local::{circumstances, project};
use crate::roots::{brent_min, brent_root, sign_changes};
use crate::time::{Tt, Ut};
use std::f64::consts::TAU;

/// A geodetic position, degrees (longitude east positive, in −180…180).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct LatLon {
    /// Latitude, degrees.
    pub lat: f64,
    /// Longitude, degrees east.
    pub lon: f64,
}

/// Where the line through fundamental-plane point (ξ, η), parallel to the
/// shadow axis, meets the ellipsoid on the Sun-facing side. Returns the
/// place and its ζ, or `None` if the line misses the Earth.
pub fn ground_point(e: &Elements, xi: f64, eta: f64) -> Option<(LatLon, f64)> {
    let (sd, cd) = e.d.sin_cos();
    let rho1 = (1.0 - E2 * cd * cd).sqrt();
    let y1 = eta / rho1;
    let sd1 = sd / rho1;
    let cd1 = (1.0 - E2).sqrt() * cd / rho1;
    let b = 1.0 - xi * xi - y1 * y1;
    if b < 0.0 {
        return None;
    }
    let zeta1 = b.sqrt();
    let sin_phi1 = zeta1 * sd1 + y1 * cd1;
    let h = xi.atan2(zeta1 * cd1 - y1 * sd1);
    let phi1 = sin_phi1.clamp(-1.0, 1.0).asin();
    let lat = geodetic_from_reduced(phi1).to_degrees();
    let lon = ((h - e.mu).to_degrees() + 180.0).rem_euclid(360.0) - 180.0;
    // ζ in true (unstretched) units, via the ordinary observer projection.
    let obs = Observer {
        lat_deg: lat,
        lon_deg: lon,
        height_m: 0.0,
    };
    Some((LatLon { lat, lon }, project(e, &obs).zeta))
}

/// Point of the central line at `t` hours, if the axis meets the Earth.
pub fn central_point(b: &Besselian, t: f64) -> Option<LatLon> {
    let e = b.at(t);
    ground_point(&e, e.x, e.y).map(|(p, _)| p)
}

/// The interval (hours) during which the shadow axis meets the Earth, or
/// `None` for a non-central eclipse.
pub fn central_span(b: &Besselian) -> Option<(f64, f64)> {
    let s = b.span_hours;
    let inside = |t: f64| {
        let e = b.at(t);
        let cd = e.d.cos();
        let rho1 = (1.0 - E2 * cd * cd).sqrt();
        1.0 - e.x * e.x - (e.y / rho1).powi(2)
    };
    let (t_g, _) = brent_min(|t| -inside(t), -s, s, 1e-10);
    if inside(t_g) <= 0.0 {
        return None;
    }
    let start = sign_changes(inside, -s, t_g, 400)
        .first()
        .and_then(|&(a, z)| brent_root(inside, a, z, 1e-10).ok());
    let end = sign_changes(inside, t_g, s, 400)
        .last()
        .and_then(|&(a, z)| brent_root(inside, a, z, 1e-10).ok());
    Some((start.unwrap_or(-s), end.unwrap_or(s)))
}

/// The two limits of the umbral (or antumbral) path at `t` hours, as
/// (northern, southern). Either may be `None` near the ends of the path,
/// where the limit is not on the sunlit Earth.
pub fn limit_points(b: &Besselian, t: f64) -> (Option<LatLon>, Option<LatLon>) {
    let e = b.at(t);
    let (_, zc) = match ground_point(&e, e.x, e.y) {
        Some(g) => g,
        None => (LatLon { lat: 0.0, lon: 0.0 }, 0.0),
    };
    // Ground point on the umbral edge at position angle q.
    let edge = |q: f64| -> Option<Observer> {
        let mut zeta = zc;
        let mut place = None;
        for _ in 0..4 {
            let l = (e.l2 - zeta * e.tan_f2).abs();
            let (p, z) = ground_point(&e, e.x + l * q.sin(), e.y + l * q.cos())?;
            zeta = z;
            place = Some(p);
        }
        place.map(|p| Observer {
            lat_deg: p.lat,
            lon_deg: p.lon,
            height_m: 0.0,
        })
    };
    // Rate of change of (Δ − |L2|) for a fixed observer on the edge.
    let h = 1e-4;
    let rate = |q: f64| -> f64 {
        match edge(q) {
            Some(obs) => {
                let f = |tt: f64| {
                    let p = project(&b.at(tt), &obs);
                    p.delta() - p.l2.abs()
                };
                (f(t + h) - f(t - h)) / (2.0 * h)
            }
            None => f64::NAN,
        }
    };
    let rel = b.rates(t);
    let mut north = None;
    let mut south = None;
    for (lo, hi) in sign_changes(rate, 0.0, TAU, 72) {
        let Ok(q) = brent_root(rate, lo, hi, 1e-11) else {
            continue;
        };
        let Some(obs) = edge(q) else { continue };
        // Left of the shadow's direction of motion (x east, y north) is north.
        let (ox, oy) = (q.sin(), q.cos());
        let cross = rel.x * oy - rel.y * ox;
        let p = LatLon {
            lat: obs.lat_deg,
            lon: obs.lon_deg,
        };
        if cross > 0.0 { north = Some(p) } else { south = Some(p) }
    }
    (north, south)
}

/// East/north offsets (km) of `p` from `origin`, in the tangent plane.
fn enu_km(origin: LatLon, p: LatLon) -> (f64, f64) {
    let phi = origin.lat.to_radians();
    let a = crate::geo::EARTH_RADIUS_KM;
    let w = (1.0 - E2 * phi.sin().powi(2)).sqrt();
    let n_radius = a / w; // prime vertical
    let m_radius = a * (1.0 - E2) / w.powi(3); // meridian
    let dlon = ((p.lon - origin.lon + 540.0).rem_euclid(360.0) - 180.0).to_radians();
    (
        n_radius * phi.cos() * dlon,
        m_radius * (p.lat - origin.lat).to_radians(),
    )
}

/// The limits at one instant are not opposite each other across the path
/// (the umbra's footprint is an ellipse stretched toward the Sun), so the
/// width is the component of the north–south chord perpendicular to the
/// local direction of the central line. Both limits are parallel to the
/// central line over this distance, so the result is the path width as a
/// traveller would measure it.
fn perpendicular_width(b: &Besselian, t: f64, c: LatLon, n: LatLon, s: LatLon) -> Option<f64> {
    let dt = 1.0 / 60.0;
    let (ahead, behind) = (central_point(b, t + dt)?, central_point(b, t - dt)?);
    let (te, tn) = {
        let (e1, n1) = enu_km(c, ahead);
        let (e0, n0) = enu_km(c, behind);
        let (de, dn) = (e1 - e0, n1 - n0);
        let len = de.hypot(dn);
        (de / len, dn / len)
    };
    let (ne, nn) = enu_km(c, n);
    let (se, sn) = enu_km(c, s);
    let (ce, cn) = (ne - se, nn - sn);
    Some((ce * tn - cn * te).abs())
}

/// One row of a path table, like NASA's published ones.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct PathPoint {
    /// Hours from the elements' reference time.
    pub t: f64,
    /// Universal Time.
    pub ut: Ut,
    /// Northern limit.
    pub north: Option<LatLon>,
    /// Southern limit.
    pub south: Option<LatLon>,
    /// Central line.
    pub central: LatLon,
    /// Moon/Sun apparent diameter ratio on the central line.
    pub ratio: f64,
    /// Sun altitude on the central line, degrees.
    pub sun_altitude_deg: f64,
    /// Sun azimuth on the central line, degrees east of north.
    pub sun_azimuth_deg: f64,
    /// Width of the path measured perpendicular to the central line, km.
    pub width_km: Option<f64>,
    /// Length of totality/annularity on the central line, seconds.
    pub duration_s: Option<f64>,
}

fn row(b: &Besselian, t: f64) -> Result<Option<PathPoint>, Error> {
    let Some(c) = central_point(b, t) else { return Ok(None) };
    let (north, south) = limit_points(b, t);
    let obs = Observer {
        lat_deg: c.lat,
        lon_deg: c.lon,
        height_m: 0.0,
    };
    let p = project(&b.at(t), &obs);
    let ratio = (p.l1 - p.l2) / (p.l1 + p.l2);
    let local = circumstances(b, &obs)?;
    let e = b.at(t);
    let phi = c.lat.to_radians();
    let hh = p.hour_angle;
    let az = (-(e.d.cos()) * hh.sin()).atan2(e.d.sin() * phi.cos() - e.d.cos() * hh.cos() * phi.sin());
    Ok(Some(PathPoint {
        t,
        ut: b.ut(t),
        north,
        south,
        central: c,
        ratio,
        sun_altitude_deg: p.sin_alt.clamp(-1.0, 1.0).asin().to_degrees(),
        sun_azimuth_deg: az.to_degrees().rem_euclid(360.0),
        width_km: match (north, south) {
            (Some(n), Some(s)) => perpendicular_width(b, t, c, n, s),
            _ => None,
        },
        duration_s: local.and_then(|l| l.central_duration_s),
    }))
}

/// Path table: one row at each whole multiple of `step_minutes` of UT
/// while the axis meets the Earth, plus rows at the two ends.
///
/// # Errors
/// Propagates numerical failures from the local-circumstance solver.
pub fn path(b: &Besselian, step_minutes: f64) -> Result<Vec<PathPoint>, Error> {
    if step_minutes.is_nan() || step_minutes < 0.1 {
        return Err(Error::InvalidInput("step must be at least 0.1 minutes".into()));
    }
    let Some((t_a, t_b)) = central_span(b) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    let tiny = 1e-7;
    if let Some(r) = row(b, t_a + tiny)? {
        out.push(r);
    }
    // First whole step of UT after t_a.
    let ut_min = |t: f64| b.ut(t).0 * 1440.0;
    let mut m = (ut_min(t_a) / step_minutes).ceil() * step_minutes;
    while m < ut_min(t_b) {
        let t = b.hours_from_ut(Ut(m / 1440.0));
        if let Some(r) = row(b, t)? {
            out.push(r);
        }
        m += step_minutes;
    }
    if let Some(r) = row(b, t_b - tiny)? {
        out.push(r);
    }
    Ok(out)
}

/// Global type of a solar eclipse.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum EclipseKind {
    /// Only the penumbra touches the Earth.
    Partial,
    /// The umbra reaches the ground along the whole path.
    Total,
    /// The antumbra reaches the ground along the whole path.
    Annular,
    /// Annular near the ends of the path and total in the middle.
    Hybrid,
}

/// Summary of an eclipse at greatest eclipse (closest approach of the
/// shadow axis to the Earth's centre).
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct Greatest {
    /// Hours from the reference.
    pub t: f64,
    /// Terrestrial Time.
    pub tt: Tt,
    /// Universal Time.
    pub ut: Ut,
    /// Global type.
    pub kind: EclipseKind,
    /// Signed distance of the axis from the Earth's centre, Earth radii
    /// (positive: north of centre).
    pub gamma: f64,
    /// Where it happens (central eclipses), else the point nearest the axis.
    pub place: Option<LatLon>,
    /// Moon/Sun diameter ratio at that place (central eclipses), else the
    /// largest magnitude reached anywhere.
    pub magnitude: f64,
    /// Sun altitude at that place, degrees.
    pub sun_altitude_deg: f64,
    /// Path width there, km.
    pub width_km: Option<f64>,
    /// Duration of totality/annularity there, seconds.
    pub duration_s: Option<f64>,
}

/// Finds greatest eclipse and classifies the eclipse.
///
/// # Errors
/// Propagates numerical failures.
pub fn greatest(b: &Besselian) -> Result<Greatest, Error> {
    let s = b.span_hours;
    let (t, g2) = brent_min(
        |t| {
            let e = b.at(t);
            e.x * e.x + e.y * e.y
        },
        -s,
        s,
        1e-12,
    );
    let e = b.at(t);
    let gamma = g2.sqrt().copysign(e.y);
    if let Some(r) = row(b, t)? {
        let kind = classify(b);
        return Ok(Greatest {
            t,
            tt: b.tt(t),
            ut: b.ut(t),
            kind,
            gamma,
            place: Some(r.central),
            magnitude: r.ratio,
            sun_altitude_deg: r.sun_altitude_deg,
            width_km: r.width_km,
            duration_s: r.duration_s,
        });
    }
    // Non-central: the point of the limb nearest the axis. Work in the
    // stretched space where the Earth's outline is a unit circle.
    let cd = e.d.cos();
    let rho1 = (1.0 - E2 * cd * cd).sqrt();
    let (sx, sy) = (e.x, e.y / rho1);
    let len = sx.hypot(sy);
    let (xi, eta) = (sx / len, sy / len * rho1);
    let place = ground_point(&e, xi * (1.0 - 1e-9), eta * (1.0 - 1e-9)).map(|(p, _)| p);
    // On the limb ζ = 0, so L1 = l1 and L2 = l2.
    let delta = (e.x - xi).hypot(e.y - eta);
    let magnitude = ((e.l1 - delta) / (e.l1 + e.l2)).max(0.0);
    // At the limb ζ ≈ 0, so the umbra's radius there is |l2|.
    let umbra_touches = len < 1.0 + e.l2.abs();
    let kind = if umbra_touches {
        if e.l2 < 0.0 {
            EclipseKind::Total
        } else {
            EclipseKind::Annular
        }
    } else {
        EclipseKind::Partial
    };
    Ok(Greatest {
        t,
        tt: b.tt(t),
        ut: b.ut(t),
        kind,
        gamma,
        place,
        magnitude,
        sun_altitude_deg: 0.0,
        width_km: None,
        duration_s: None,
    })
}

/// Total, annular or hybrid, from the sign of L2 along the central line.
fn classify(b: &Besselian) -> EclipseKind {
    let Some((t_a, t_b)) = central_span(b) else {
        return EclipseKind::Partial;
    };
    let (mut tot, mut ann) = (false, false);
    for i in 0..=200 {
        let t = t_a + (t_b - t_a) * (i as f64 / 200.0).clamp(1e-6, 1.0 - 1e-6);
        let e = b.at(t);
        if let Some((_, zeta)) = ground_point(&e, e.x, e.y) {
            if e.l2 - zeta * e.tan_f2 < 0.0 {
                tot = true;
            } else {
                ann = true;
            }
        }
    }
    match (tot, ann) {
        (true, true) => EclipseKind::Hybrid,
        (true, false) => EclipseKind::Total,
        _ => EclipseKind::Annular,
    }
}
