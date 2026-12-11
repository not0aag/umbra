//! Besselian elements: the Moon's shadow in a frame that follows it.
//!
//! The *fundamental plane* passes through the Earth's centre perpendicular
//! to the shadow axis (the line from the Sun's centre through the Moon's).
//! Its axes are x toward the east of the axis direction, y toward the
//! north, z along the axis toward the Moon, all in Earth equatorial radii.
//! In that frame an eclipse is described by eight slowly varying numbers:
//!
//! | element | meaning |
//! |---|---|
//! | `x`, `y` | where the axis pierces the fundamental plane |
//! | `d` | declination of the axis direction |
//! | `mu` | Greenwich hour angle of the axis direction |
//! | `l1`, `l2` | radii of the penumbral and umbral cones in the plane (`l2 < 0`: total) |
//! | `tan_f1`, `tan_f2` | half-angles of the two cones |
//!
//! Bessel's method turns a three-body problem into plane geometry: all the
//! astronomy goes into these numbers once, and everything an observer sees
//! follows from them with trigonometry. [`Besselian::fit`] samples the
//! exact values from the ephemeris and fits polynomials in hours from a
//! reference TT instant, like the tables NASA publishes; the fit error is
//! measured and stored so callers can see it rather than trust it.

use crate::Error;
use crate::ephemeris::{Ephemeris, SunMoon, norm};
use crate::geo::EARTH_RADIUS_KM;
use crate::time::{DeltaT, Tt, Ut};
use std::f64::consts::TAU;

/// Lunar radius in Earth equatorial radii used for the **penumbral** cone
/// (partial-phase contacts). IAU value adopted by NASA's eclipse pages.
pub const K_PENUMBRA: f64 = 0.272_507_6;
/// Smaller lunar radius used for the **umbral/antumbral** cone. It
/// approximates the mean depth of the lunar valleys along the limb, which
/// gives better total-phase durations than the mean radius.
pub const K_UMBRA: f64 = 0.272_281;
/// Solar radius, km (959.63″ at 1 au).
pub const SUN_RADIUS_KM: f64 = 696_000.0;
/// Degree of the fitted polynomials.
pub const DEGREE: usize = 5;

/// How Sun and Moon directions are formed (see [`crate::ephemeris`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Convention {
    /// Classical apparent places: light time plus annual aberration on
    /// both bodies (default; correct at the Earth's surface).
    #[default]
    Apparent,
    /// Light-time corrected barycentric positions without aberration.
    /// Exact only for a ray reaching the Earth's centre; places the shadow
    /// about 0.6 km off at the surface. Kept for comparison.
    Geometric,
}

/// Choices that change the elements.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct FitOptions {
    /// Lunar radius for the umbral cone, Earth radii.
    pub k_umbra: f64,
    /// Lunar radius for the penumbral cone, Earth radii.
    pub k_penumbra: f64,
    /// Position convention.
    pub convention: Convention,
}

impl Default for FitOptions {
    fn default() -> FitOptions {
        FitOptions {
            k_umbra: K_UMBRA,
            k_penumbra: K_PENUMBRA,
            convention: Convention::Apparent,
        }
    }
}

/// Instantaneous values of the elements (or of their hourly rates, from
/// [`Besselian::rates`]).
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Elements {
    /// Axis intercept, east component, Earth radii.
    pub x: f64,
    /// Axis intercept, north component, Earth radii.
    pub y: f64,
    /// Declination of the shadow axis, radians.
    pub d: f64,
    /// Greenwich hour angle of the shadow axis, radians (not wrapped).
    pub mu: f64,
    /// Penumbral radius in the fundamental plane, Earth radii.
    pub l1: f64,
    /// Umbral radius in the fundamental plane, Earth radii (negative: total).
    pub l2: f64,
    /// Tangent of the penumbral cone half-angle.
    pub tan_f1: f64,
    /// Tangent of the umbral cone half-angle.
    pub tan_f2: f64,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Computes the elements exactly from one Sun/Moon configuration, with
/// the default lunar radii.
pub fn instantaneous(sm: &SunMoon) -> Elements {
    instantaneous_with(sm, K_PENUMBRA, K_UMBRA)
}

/// As [`instantaneous`], with explicit lunar radii (Earth radii).
pub fn instantaneous_with(sm: &SunMoon, k_penumbra: f64, k_umbra: f64) -> Elements {
    let s = sm.sun.map(|c| c / EARTH_RADIUS_KM);
    let m = sm.moon.map(|c| c / EARTH_RADIUS_KM);
    let g = [s[0] - m[0], s[1] - m[1], s[2] - m[2]];
    let gn = norm(g);
    let a = g[1].atan2(g[0]);
    let d = (g[2] / gn).asin();
    let (sa, ca) = a.sin_cos();
    let (sd, cd) = d.sin_cos();
    let i = [-sa, ca, 0.0];
    let j = [-sd * ca, -sd * sa, cd];
    let k = [cd * ca, cd * sa, sd];
    let (x, y, z) = (dot(m, i), dot(m, j), dot(m, k));
    let rs = SUN_RADIUS_KM / EARTH_RADIUS_KM;
    let f1 = ((rs + k_penumbra) / gn).asin();
    let f2 = ((rs - k_umbra) / gn).asin();
    let (tan_f1, tan_f2) = (f1.tan(), f2.tan());
    Elements {
        x,
        y,
        d,
        mu: (sm.orientation.gast - a).rem_euclid(TAU),
        l1: z * tan_f1 + k_penumbra / f1.cos(),
        l2: z * tan_f2 - k_umbra / f2.cos(),
        tan_f1,
        tan_f2,
    }
}

/// A polynomial in hours from the reference instant, lowest power first.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub struct Poly(pub Vec<f64>);

impl Poly {
    /// Value at `t` hours.
    pub fn eval(&self, t: f64) -> f64 {
        self.0.iter().rev().fold(0.0, |acc, c| acc * t + c)
    }
    /// First derivative (per hour) at `t` hours.
    pub fn deriv(&self, t: f64) -> f64 {
        self.0
            .iter()
            .enumerate()
            .skip(1)
            .rev()
            .fold(0.0, |acc, (n, c)| acc * t + n as f64 * c)
    }
}

/// Fitted Besselian elements for one eclipse.
#[derive(Debug, Clone, serde::Serialize)]
pub struct Besselian {
    /// Reference instant (TT); polynomial argument is hours from here.
    pub t0: Tt,
    /// ΔT = TT − UT1 used throughout, seconds.
    pub delta_t: f64,
    /// Fit valid for |t| ≤ this many hours.
    pub span_hours: f64,
    /// x(t)
    pub x: Poly,
    /// y(t)
    pub y: Poly,
    /// d(t), radians
    pub d: Poly,
    /// μ(t), radians, unwrapped
    pub mu: Poly,
    /// l1(t)
    pub l1: Poly,
    /// l2(t)
    pub l2: Poly,
    /// tan f1(t)
    pub tan_f1: Poly,
    /// tan f2(t)
    pub tan_f2: Poly,
    /// Options the elements were computed with.
    pub options: FitOptions,
    /// Largest fit error found when re-checking against the ephemeris
    /// (x, y, l1, l2 in Earth radii; d, μ in radians times one Earth radius,
    /// i.e. all expressed as a displacement on the fundamental plane).
    pub max_residual: f64,
}

impl Besselian {
    /// Samples the ephemeris every 10 minutes over `t0 ± span_hours`,
    /// fits degree-[`DEGREE`] polynomials by least squares, then checks the
    /// fit against fresh samples at the midpoints.
    ///
    /// # Errors
    /// Propagates ephemeris errors (e.g. out of coverage); returns
    /// [`Error::Numerical`] if the least-squares system is singular.
    pub fn fit(eph: &Ephemeris, t0: Tt, delta_t: DeltaT, span_hours: f64) -> Result<Besselian, Error> {
        Besselian::fit_with(eph, t0, delta_t, span_hours, FitOptions::default())
    }

    /// As [`Besselian::fit`], with explicit [`FitOptions`].
    ///
    /// # Errors
    /// As [`Besselian::fit`].
    pub fn fit_with(
        eph: &Ephemeris,
        t0: Tt,
        delta_t: DeltaT,
        span_hours: f64,
        options: FitOptions,
    ) -> Result<Besselian, Error> {
        if !(span_hours > 0.5 && span_hours <= 12.0) {
            return Err(Error::InvalidInput(format!("span {span_hours} h must be in (0.5, 12]")));
        }
        let dt = delta_t.seconds_at(t0.to_ut(69.0));
        let sample = |t: f64| -> Result<Elements, Error> {
            let tt = t0.plus_hours(t);
            let sm = match options.convention {
                Convention::Geometric => eph.sun_moon(tt, tt.to_ut(dt))?,
                Convention::Apparent => eph.sun_moon_apparent(tt, tt.to_ut(dt))?,
            };
            Ok(instantaneous_with(&sm, options.k_penumbra, options.k_umbra))
        };
        let n = (span_hours * 6.0).round() as usize; // 10-minute steps each side
        let ts: Vec<f64> = (0..=2 * n)
            .map(|i| -span_hours + span_hours * i as f64 / n as f64)
            .collect();
        let mut samples = Vec::with_capacity(ts.len());
        for &t in &ts {
            samples.push(sample(t)?);
        }
        // Unwrap μ so it is smooth across 0/2π.
        let mut mus: Vec<f64> = samples.iter().map(|e| e.mu).collect();
        for i in 1..mus.len() {
            let step = mus[i] - mus[i - 1];
            mus[i] -= TAU * (step / TAU).round();
        }
        let pick = |f: &dyn Fn(&Elements) -> f64| -> Vec<f64> { samples.iter().map(f).collect() };
        let fit = |v: &[f64]| lstsq(&ts, v, DEGREE, span_hours);
        let mut b = Besselian {
            t0,
            delta_t: dt,
            span_hours,
            x: fit(&pick(&|e| e.x))?,
            y: fit(&pick(&|e| e.y))?,
            d: fit(&pick(&|e| e.d))?,
            mu: fit(&mus)?,
            l1: fit(&pick(&|e| e.l1))?,
            l2: fit(&pick(&|e| e.l2))?,
            tan_f1: fit(&pick(&|e| e.tan_f1))?,
            tan_f2: fit(&pick(&|e| e.tan_f2))?,
            options,
            max_residual: 0.0,
        };
        let mut worst = 0.0f64;
        for w in ts.windows(2) {
            let t = 0.5 * (w[0] + w[1]);
            let exact = sample(t)?;
            let fitted = b.at(t);
            let dmu = (fitted.mu - exact.mu + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
            for err in [
                fitted.x - exact.x,
                fitted.y - exact.y,
                fitted.l1 - exact.l1,
                fitted.l2 - exact.l2,
                fitted.d - exact.d,
                dmu * exact.d.cos(),
            ] {
                worst = worst.max(err.abs());
            }
        }
        b.max_residual = worst;
        Ok(b)
    }

    /// Element values at `t` hours from [`Besselian::t0`].
    pub fn at(&self, t: f64) -> Elements {
        Elements {
            x: self.x.eval(t),
            y: self.y.eval(t),
            d: self.d.eval(t),
            mu: self.mu.eval(t),
            l1: self.l1.eval(t),
            l2: self.l2.eval(t),
            tan_f1: self.tan_f1.eval(t),
            tan_f2: self.tan_f2.eval(t),
        }
    }

    /// Hourly rates of change at `t` (radians per hour for `d` and `mu`).
    pub fn rates(&self, t: f64) -> Elements {
        Elements {
            x: self.x.deriv(t),
            y: self.y.deriv(t),
            d: self.d.deriv(t),
            mu: self.mu.deriv(t),
            l1: self.l1.deriv(t),
            l2: self.l2.deriv(t),
            tan_f1: self.tan_f1.deriv(t),
            tan_f2: self.tan_f2.deriv(t),
        }
    }

    /// The TT instant `t` hours from the reference.
    pub fn tt(&self, t: f64) -> Tt {
        self.t0.plus_hours(t)
    }

    /// The UT instant `t` hours from the reference.
    pub fn ut(&self, t: f64) -> Ut {
        self.tt(t).to_ut(self.delta_t)
    }

    /// Hours from the reference for a UT instant.
    pub fn hours_from_ut(&self, ut: Ut) -> f64 {
        (ut.to_tt(self.delta_t).0 - self.t0.0) * 24.0
    }
}

/// Least-squares polynomial fit on normalised abscissae τ = t/span, solved
/// by Householder QR for stability; returns coefficients in powers of t.
fn lstsq(ts: &[f64], v: &[f64], degree: usize, span: f64) -> Result<Poly, Error> {
    let m = ts.len();
    let n = degree + 1;
    // Column-major design matrix.
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|p| ts.iter().map(|t| (t / span).powi(p as i32)).collect())
        .collect();
    let mut b = v.to_vec();
    for k in 0..n {
        let norm_k = a[k][k..].iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_k == 0.0 {
            return Err(Error::Numerical("singular least-squares system".into()));
        }
        let alpha = if a[k][k] > 0.0 { -norm_k } else { norm_k };
        let mut u: Vec<f64> = a[k][k..].to_vec();
        u[0] -= alpha;
        let un = u.iter().map(|x| x * x).sum::<f64>();
        if un == 0.0 {
            continue;
        }
        let reflect = |col: &mut [f64]| {
            let s = 2.0 * col.iter().zip(&u).map(|(c, w)| c * w).sum::<f64>() / un;
            col.iter_mut().zip(&u).for_each(|(c, w)| *c -= s * w);
        };
        for col in a.iter_mut().skip(k) {
            reflect(&mut col[k..]);
        }
        reflect(&mut b[k..]);
    }
    let mut c = vec![0.0; n];
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| a[j][k] * c[j]).sum();
        c[k] = (b[k] - s) / a[k][k];
    }
    debug_assert!(m >= n);
    Ok(Poly(
        c.iter().enumerate().map(|(p, ck)| ck / span.powi(p as i32)).collect(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly_eval_and_derivative() {
        let p = Poly(vec![1.0, -2.0, 0.5, 3.0]);
        let t = 1.7;
        assert!((p.eval(t) - (1.0 - 2.0 * t + 0.5 * t * t + 3.0 * t * t * t)).abs() < 1e-12);
        assert!((p.deriv(t) - (-2.0 + t + 9.0 * t * t)).abs() < 1e-12);
    }

    #[test]
    fn lstsq_recovers_exact_polynomial() {
        let truth = Poly(vec![0.3, -0.5, 1e-4, 2e-6, -3e-7, 1e-9]);
        let ts: Vec<f64> = (0..=48).map(|i| -4.0 + i as f64 / 6.0).collect();
        let v: Vec<f64> = ts.iter().map(|&t| truth.eval(t)).collect();
        let fit = lstsq(&ts, &v, 5, 4.0).unwrap();
        for (a, b) in fit.0.iter().zip(&truth.0) {
            assert!((a - b).abs() < 1e-12, "{a} vs {b}");
        }
    }
}
