//! Geocentric positions of the Sun and Moon from a JPL DE ephemeris.
//!
//! Two conventions are offered for the directions that define the shadow
//! axis.
//!
//! [`Ephemeris::sun_moon_apparent`] (the default in
//! [`crate::besselian::FitOptions`]) gives classical *apparent places*:
//! light-time corrected positions with annual aberration applied to both
//! bodies. In the Earth's frame light travels along the aberrated
//! direction, and the Moon's position is its geocentric one a light time
//! earlier, so the line built from apparent places is the path the
//! grazing rays actually follow near the Earth, at every distance from the
//! geocentre (to about 20 m, from the Moon's own geocentric motion).
//!
//! [`Ephemeris::sun_moon`] gives *geometric* positions in the barycentric
//! frame with no aberration:
//!
//! ```text
//! r_sun  = Sun(t − τ☉) − Earth(t)      τ☉ ≈ 499 s, solved iteratively
//! r_moon = Moon(t − τ☾) − Earth(t)     τ☾ ≈ 1.3 s
//! ```
//!
//! That is exact for the ray reaching the Earth's centre. A ray reaching
//! a point ζ closer to the Moon passed it ζ/c earlier in its flight, so
//! later in time by ζ/c, and the Moon had moved v·ζ/c ≈ 0.6 km further
//! along the Earth's orbit. The geometric line misses that shift. See
//! `docs/METHODOLOGY.md`.
//!
//! NAIF IDs used: 0 solar-system barycentre, 3 Earth–Moon barycentre,
//! 10 Sun, 301 Moon, 399 Earth.

use crate::Error;
use crate::frames::{EarthOrientation, mul};
use crate::spk::Spk;
use crate::time::{Tt, Ut};

/// Speed of light, km/s (exact, SI).
pub const C_KM_S: f64 = 299_792.458;

const SSB: i32 = 0;
const EMB: i32 = 3;
const SUN: i32 = 10;
const MOON: i32 = 301;
const EARTH: i32 = 399;

/// Geocentric Sun and Moon vectors (km) in the true equator and equinox of
/// date, plus Earth orientation, at one instant.
#[derive(Debug, Clone, Copy)]
pub struct SunMoon {
    /// Geocentric Sun, km, true equator & equinox of date.
    pub sun: [f64; 3],
    /// Geocentric Moon, km, true equator & equinox of date.
    pub moon: [f64; 3],
    /// Earth orientation used for the transformation.
    pub orientation: EarthOrientation,
}

/// Source of Sun and Moon positions.
#[derive(Debug, Clone)]
pub struct Ephemeris {
    spk: Spk,
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
/// Euclidean norm.
pub fn norm(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

impl Ephemeris {
    /// Wraps a loaded SPK file. Checks the required segments exist.
    ///
    /// # Errors
    /// [`Error::Ephemeris`] if the file lacks Sun, Moon or Earth segments.
    pub fn new(spk: Spk) -> Result<Ephemeris, Error> {
        for (t, c) in [(SUN, SSB), (EMB, SSB), (MOON, EMB), (EARTH, EMB)] {
            if !spk.segments().iter().any(|s| s.target == t && s.center == c) {
                return Err(Error::Ephemeris(format!(
                    "ephemeris lacks body {t} relative to {c}; a JPL DE file (e.g. de421.bsp) is required"
                )));
            }
        }
        Ok(Ephemeris { spk })
    }

    /// Time span (TT Julian dates) over which all four segments have data.
    pub fn coverage(&self) -> (Tt, Tt) {
        let mut lo = f64::NEG_INFINITY;
        let mut hi = f64::INFINITY;
        for (t, c) in [(SUN, SSB), (EMB, SSB), (MOON, EMB), (EARTH, EMB)] {
            let (a, b) = self
                .spk
                .segments()
                .iter()
                .filter(|s| s.target == t && s.center == c)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| {
                    (a.min(s.start), b.max(s.end))
                });
            lo = lo.max(a);
            hi = hi.min(b);
        }
        // Leave room for the Sun's light-time (~500 s) at the start.
        let to_jd = |s: f64| crate::time::J2000 + s / crate::time::SECONDS_PER_DAY;
        (Tt(to_jd(lo + 600.0)), Tt(to_jd(hi)))
    }

    fn emb(&self, et: f64) -> Result<[f64; 3], Error> {
        Ok(self.spk.state(EMB, SSB, et)?.0)
    }

    /// Barycentric position of the Earth, km.
    fn earth_ssb(&self, et: f64) -> Result<[f64; 3], Error> {
        Ok(add(self.emb(et)?, self.spk.state(EARTH, EMB, et)?.0))
    }

    fn moon_ssb(&self, et: f64) -> Result<[f64; 3], Error> {
        Ok(add(self.emb(et)?, self.spk.state(MOON, EMB, et)?.0))
    }

    fn sun_ssb(&self, et: f64) -> Result<[f64; 3], Error> {
        Ok(self.spk.state(SUN, SSB, et)?.0)
    }

    /// Light-time corrected geocentric vector of a body, ICRF, km.
    fn retarded(
        &self,
        et: f64,
        earth: [f64; 3],
        body: impl Fn(f64) -> Result<[f64; 3], Error>,
    ) -> Result<[f64; 3], Error> {
        let mut r = sub(body(et)?, earth);
        // Fixed-point iteration converges by a factor ~v/c ≈ 1e-4 per step.
        for _ in 0..3 {
            let tau = norm(r) / C_KM_S;
            r = sub(body(et - tau)?, earth);
        }
        Ok(r)
    }

    /// Geocentric Sun and Moon at TT instant `tt`, with `ut1` for Earth
    /// rotation (TDB is taken equal to TT; the < 2 ms difference is
    /// negligible here).
    ///
    /// # Errors
    /// [`Error::OutOfRange`] outside the ephemeris coverage.
    pub fn sun_moon(&self, tt: Tt, ut1: Ut) -> Result<SunMoon, Error> {
        let et = tt.seconds_since_j2000();
        let earth = self.earth_ssb(et)?;
        let sun_icrf = self.retarded(et, earth, |t| self.sun_ssb(t))?;
        let moon_icrf = self.retarded(et, earth, |t| self.moon_ssb(t))?;
        let orientation = EarthOrientation::at(tt, ut1);
        Ok(SunMoon {
            sun: mul(&orientation.npb, sun_icrf),
            moon: mul(&orientation.npb, moon_icrf),
            orientation,
        })
    }

    /// Like [`Ephemeris::sun_moon`] but in the classical "apparent place"
    /// convention: first-order annual aberration from the Earth's
    /// barycentric velocity applied to both directions, distances kept.
    ///
    /// # Errors
    /// [`Error::OutOfRange`] outside the ephemeris coverage.
    pub fn sun_moon_apparent(&self, tt: Tt, ut1: Ut) -> Result<SunMoon, Error> {
        let et = tt.seconds_since_j2000();
        let earth = self.earth_ssb(et)?;
        let v = add(self.spk.state(EMB, SSB, et)?.1, self.spk.state(EARTH, EMB, et)?.1).map(|c| c / C_KM_S);
        let aberrate = |r: [f64; 3]| {
            let d = norm(r);
            let u = r.map(|c| c / d);
            let uv = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
            let w = [
                u[0] + v[0] - uv * u[0],
                u[1] + v[1] - uv * u[1],
                u[2] + v[2] - uv * u[2],
            ];
            let wn = norm(w);
            w.map(|c| c * d / wn)
        };
        let sun_icrf = aberrate(self.retarded(et, earth, |t| self.sun_ssb(t))?);
        let moon_icrf = aberrate(self.retarded(et, earth, |t| self.moon_ssb(t))?);
        let orientation = EarthOrientation::at(tt, ut1);
        Ok(SunMoon {
            sun: mul(&orientation.npb, sun_icrf),
            moon: mul(&orientation.npb, moon_icrf),
            orientation,
        })
    }
}
