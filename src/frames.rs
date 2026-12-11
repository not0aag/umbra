//! Earth orientation: GCRS → true equator and equinox of date, and sidereal time.
//!
//! Besselian elements are defined in the frame of the true equator and
//! equinox of date, and the Greenwich hour angle of the shadow axis needs
//! Greenwich *apparent* sidereal time. The models are:
//!
//! * frame bias + precession: IAU 2006 (Fukushima–Williams angles), from
//!   ERFA `eraPfw06`/`eraObl06`;
//! * nutation: IAU 2000B (77 luni-solar terms plus fixed planetary offsets),
//!   from ERFA `eraNut00b`, about 1 mas from the full IAU 2000A model;
//! * sidereal time: IAU 2006 GMST (`eraGmst06`, via the Earth rotation angle
//!   `eraEra00`) plus the equation of the equinoxes `Δψ cos εA`. The
//!   complementary terms (`eraEect00`, < 3 mas) are omitted: 3 mas of Earth
//!   rotation moves a point on the equator by 0.1 m.
//!
//! ERFA is © the ERFA authors and derived from IAU SOFA; it is distributed
//! under the BSD 3-clause licence. Coefficients were transcribed
//! mechanically; see `docs/THIRD_PARTY.md`. Rotation conventions match ERFA
//! (`eraRx`/`eraRz` rotate the *frame*, i.e. they are passive rotations).

use std::f64::consts::TAU;

use crate::time::{J2000, Tt, Ut};

/// A 3×3 rotation matrix, row-major.
pub type Mat3 = [[f64; 3]; 3];

/// Arcseconds to radians.
pub const ARCSEC: f64 = std::f64::consts::PI / (180.0 * 3600.0);

fn rx(phi: f64, r: &Mat3) -> Mat3 {
    let (s, c) = phi.sin_cos();
    [
        r[0],
        [
            c * r[1][0] + s * r[2][0],
            c * r[1][1] + s * r[2][1],
            c * r[1][2] + s * r[2][2],
        ],
        [
            -s * r[1][0] + c * r[2][0],
            -s * r[1][1] + c * r[2][1],
            -s * r[1][2] + c * r[2][2],
        ],
    ]
}

fn rz(psi: f64, r: &Mat3) -> Mat3 {
    let (s, c) = psi.sin_cos();
    [
        [
            c * r[0][0] + s * r[1][0],
            c * r[0][1] + s * r[1][1],
            c * r[0][2] + s * r[1][2],
        ],
        [
            -s * r[0][0] + c * r[1][0],
            -s * r[0][1] + c * r[1][1],
            -s * r[0][2] + c * r[1][2],
        ],
        r[2],
    ]
}

/// Multiplies a matrix by a column vector.
pub fn mul(m: &Mat3, v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

const IDENTITY: Mat3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

/// Fukushima–Williams bias-precession angles (γ̄, φ̄, ψ̄) and the mean
/// obliquity εA, all in radians (ERFA `eraPfw06`, `eraObl06`).
fn pfw06(t: f64) -> (f64, f64, f64, f64) {
    let gamb = (-0.052928
        + (10.556378 + (0.4932044 + (-0.00031238 + (-0.000002788 + 0.0000000260 * t) * t) * t) * t) * t)
        * ARCSEC;
    let phib = (84381.412819
        + (-46.811016 + (0.0511268 + (0.00053289 + (-0.000000440 + -0.0000000176 * t) * t) * t) * t) * t)
        * ARCSEC;
    let psib = (-0.041775
        + (5038.481484 + (1.5584175 + (-0.00018522 + (-0.000026452 + -0.0000000148 * t) * t) * t) * t) * t)
        * ARCSEC;
    let epsa = obl06(t);
    (gamb, phib, psib, epsa)
}

/// Mean obliquity of the ecliptic, IAU 2006 (ERFA `eraObl06`), radians.
fn obl06(t: f64) -> f64 {
    (84381.406 + (-46.836769 + (-0.0001831 + (0.00200340 + (-0.000000576 + -0.0000000434 * t) * t) * t) * t) * t)
        * ARCSEC
}

/// Nutation in longitude and obliquity (Δψ, Δε), radians, IAU 2000B
/// (ERFA `eraNut00b`). `t` is TT Julian centuries since J2000.
pub fn nut00b(t: f64) -> (f64, f64) {
    const U2R: f64 = ARCSEC / 1e7; // 0.1 µas → rad
    const TURNAS: f64 = 1_296_000.0;
    let el = (485868.249036 + 1717915923.2178 * t).rem_euclid(TURNAS) * ARCSEC;
    let elp = (1287104.79305 + 129596581.0481 * t).rem_euclid(TURNAS) * ARCSEC;
    let f = (335779.526232 + 1739527262.8478 * t).rem_euclid(TURNAS) * ARCSEC;
    let d = (1072260.70369 + 1602961601.2090 * t).rem_euclid(TURNAS) * ARCSEC;
    let om = (450160.398036 + -6962890.5431 * t).rem_euclid(TURNAS) * ARCSEC;
    let (mut dp, mut de) = (0.0, 0.0);
    // Smallest terms first, as ERFA does, to limit rounding error.
    for (n, c) in NUT00B.iter().rev() {
        let arg = (f64::from(n[0]) * el
            + f64::from(n[1]) * elp
            + f64::from(n[2]) * f
            + f64::from(n[3]) * d
            + f64::from(n[4]) * om)
            .rem_euclid(TAU);
        let (s, co) = arg.sin_cos();
        dp += (c[0] + c[1] * t) * s + c[2] * co;
        de += (c[3] + c[4] * t) * co + c[5] * s;
    }
    // Fixed offsets in lieu of planetary terms (−0.135 mas, +0.388 mas).
    (dp * U2R - 0.135e-3 * ARCSEC, de * U2R + 0.388e-3 * ARCSEC)
}

/// Orientation of the Earth at an instant.
#[derive(Debug, Clone, Copy)]
pub struct EarthOrientation {
    /// GCRS → true equator and equinox of date (bias-precession-nutation).
    pub npb: Mat3,
    /// Greenwich apparent sidereal time, radians in [0, 2π).
    pub gast: f64,
}

impl EarthOrientation {
    /// Computes the matrix and GAST for a TT instant and the matching UT1.
    pub fn at(tt: Tt, ut1: Ut) -> EarthOrientation {
        let t = tt.centuries_since_j2000();
        let (gamb, phib, psib, epsa) = pfw06(t);
        let (dpsi, deps) = nut00b(t);
        let npb = fw2m(gamb, phib, psib + dpsi, epsa + deps);
        let gast = (gmst06(ut1, t) + dpsi * epsa.cos()).rem_euclid(TAU);
        EarthOrientation { npb, gast }
    }
}

/// Fukushima–Williams angles → rotation matrix (ERFA `eraFw2m`).
fn fw2m(gamb: f64, phib: f64, psi: f64, eps: f64) -> Mat3 {
    let r = rz(gamb, &IDENTITY);
    let r = rx(phib, &r);
    let r = rz(-psi, &r);
    rx(-eps, &r)
}

/// Earth rotation angle (ERFA `eraEra00`), radians.
pub fn era00(ut1: Ut) -> f64 {
    let t = ut1.0 - J2000;
    let f = ut1.0.rem_euclid(1.0);
    (TAU * (f + 0.7790572732640 + 0.00273781191135448 * t)).rem_euclid(TAU)
}

/// Greenwich mean sidereal time, IAU 2006 (ERFA `eraGmst06`), radians.
fn gmst06(ut1: Ut, t: f64) -> f64 {
    (era00(ut1)
        + (0.014506 + (4612.156534 + (1.3915817 + (-0.00000044 + (-0.000029956 + -0.0000000368 * t) * t) * t) * t) * t)
            * ARCSEC)
        .rem_euclid(TAU)
}

/// Julian centuries for a raw TT Julian date (helper for tests).
#[cfg(test)]
fn centuries(jd: f64) -> f64 {
    (jd - J2000) / crate::time::DAYS_PER_CENTURY
}

/// IAU 2000B luni-solar nutation series: multipliers of (l, l′, F, D, Ω)
/// and coefficients (ψ sin, ψ t·sin, ψ cos, ε cos, ε t·cos, ε sin) in 0.1 µas.
#[rustfmt::skip]
const NUT00B: [([i8; 5], [f64; 6]); 77] = [
    ([0, 0, 0, 0, 1], [-172064161.0, -174666.0, 33386.0, 92052331.0, 9086.0, 15377.0]),
    ([0, 0, 2, -2, 2], [-13170906.0, -1675.0, -13696.0, 5730336.0, -3015.0, -4587.0]),
    ([0, 0, 2, 0, 2], [-2276413.0, -234.0, 2796.0, 978459.0, -485.0, 1374.0]),
    ([0, 0, 0, 0, 2], [2074554.0, 207.0, -698.0, -897492.0, 470.0, -291.0]),
    ([0, 1, 0, 0, 0], [1475877.0, -3633.0, 11817.0, 73871.0, -184.0, -1924.0]),
    ([0, 1, 2, -2, 2], [-516821.0, 1226.0, -524.0, 224386.0, -677.0, -174.0]),
    ([1, 0, 0, 0, 0], [711159.0, 73.0, -872.0, -6750.0, 0.0, 358.0]),
    ([0, 0, 2, 0, 1], [-387298.0, -367.0, 380.0, 200728.0, 18.0, 318.0]),
    ([1, 0, 2, 0, 2], [-301461.0, -36.0, 816.0, 129025.0, -63.0, 367.0]),
    ([0, -1, 2, -2, 2], [215829.0, -494.0, 111.0, -95929.0, 299.0, 132.0]),
    ([0, 0, 2, -2, 1], [128227.0, 137.0, 181.0, -68982.0, -9.0, 39.0]),
    ([-1, 0, 2, 0, 2], [123457.0, 11.0, 19.0, -53311.0, 32.0, -4.0]),
    ([-1, 0, 0, 2, 0], [156994.0, 10.0, -168.0, -1235.0, 0.0, 82.0]),
    ([1, 0, 0, 0, 1], [63110.0, 63.0, 27.0, -33228.0, 0.0, -9.0]),
    ([-1, 0, 0, 0, 1], [-57976.0, -63.0, -189.0, 31429.0, 0.0, -75.0]),
    ([-1, 0, 2, 2, 2], [-59641.0, -11.0, 149.0, 25543.0, -11.0, 66.0]),
    ([1, 0, 2, 0, 1], [-51613.0, -42.0, 129.0, 26366.0, 0.0, 78.0]),
    ([-2, 0, 2, 0, 1], [45893.0, 50.0, 31.0, -24236.0, -10.0, 20.0]),
    ([0, 0, 0, 2, 0], [63384.0, 11.0, -150.0, -1220.0, 0.0, 29.0]),
    ([0, 0, 2, 2, 2], [-38571.0, -1.0, 158.0, 16452.0, -11.0, 68.0]),
    ([0, -2, 2, -2, 2], [32481.0, 0.0, 0.0, -13870.0, 0.0, 0.0]),
    ([-2, 0, 0, 2, 0], [-47722.0, 0.0, -18.0, 477.0, 0.0, -25.0]),
    ([2, 0, 2, 0, 2], [-31046.0, -1.0, 131.0, 13238.0, -11.0, 59.0]),
    ([1, 0, 2, -2, 2], [28593.0, 0.0, -1.0, -12338.0, 10.0, -3.0]),
    ([-1, 0, 2, 0, 1], [20441.0, 21.0, 10.0, -10758.0, 0.0, -3.0]),
    ([2, 0, 0, 0, 0], [29243.0, 0.0, -74.0, -609.0, 0.0, 13.0]),
    ([0, 0, 2, 0, 0], [25887.0, 0.0, -66.0, -550.0, 0.0, 11.0]),
    ([0, 1, 0, 0, 1], [-14053.0, -25.0, 79.0, 8551.0, -2.0, -45.0]),
    ([-1, 0, 0, 2, 1], [15164.0, 10.0, 11.0, -8001.0, 0.0, -1.0]),
    ([0, 2, 2, -2, 2], [-15794.0, 72.0, -16.0, 6850.0, -42.0, -5.0]),
    ([0, 0, -2, 2, 0], [21783.0, 0.0, 13.0, -167.0, 0.0, 13.0]),
    ([1, 0, 0, -2, 1], [-12873.0, -10.0, -37.0, 6953.0, 0.0, -14.0]),
    ([0, -1, 0, 0, 1], [-12654.0, 11.0, 63.0, 6415.0, 0.0, 26.0]),
    ([-1, 0, 2, 2, 1], [-10204.0, 0.0, 25.0, 5222.0, 0.0, 15.0]),
    ([0, 2, 0, 0, 0], [16707.0, -85.0, -10.0, 168.0, -1.0, 10.0]),
    ([1, 0, 2, 2, 2], [-7691.0, 0.0, 44.0, 3268.0, 0.0, 19.0]),
    ([-2, 0, 2, 0, 0], [-11024.0, 0.0, -14.0, 104.0, 0.0, 2.0]),
    ([0, 1, 2, 0, 2], [7566.0, -21.0, -11.0, -3250.0, 0.0, -5.0]),
    ([0, 0, 2, 2, 1], [-6637.0, -11.0, 25.0, 3353.0, 0.0, 14.0]),
    ([0, -1, 2, 0, 2], [-7141.0, 21.0, 8.0, 3070.0, 0.0, 4.0]),
    ([0, 0, 0, 2, 1], [-6302.0, -11.0, 2.0, 3272.0, 0.0, 4.0]),
    ([1, 0, 2, -2, 1], [5800.0, 10.0, 2.0, -3045.0, 0.0, -1.0]),
    ([2, 0, 2, -2, 2], [6443.0, 0.0, -7.0, -2768.0, 0.0, -4.0]),
    ([-2, 0, 0, 2, 1], [-5774.0, -11.0, -15.0, 3041.0, 0.0, -5.0]),
    ([2, 0, 2, 0, 1], [-5350.0, 0.0, 21.0, 2695.0, 0.0, 12.0]),
    ([0, -1, 2, -2, 1], [-4752.0, -11.0, -3.0, 2719.0, 0.0, -3.0]),
    ([0, 0, 0, -2, 1], [-4940.0, -11.0, -21.0, 2720.0, 0.0, -9.0]),
    ([-1, -1, 0, 2, 0], [7350.0, 0.0, -8.0, -51.0, 0.0, 4.0]),
    ([2, 0, 0, -2, 1], [4065.0, 0.0, 6.0, -2206.0, 0.0, 1.0]),
    ([1, 0, 0, 2, 0], [6579.0, 0.0, -24.0, -199.0, 0.0, 2.0]),
    ([0, 1, 2, -2, 1], [3579.0, 0.0, 5.0, -1900.0, 0.0, 1.0]),
    ([1, -1, 0, 0, 0], [4725.0, 0.0, -6.0, -41.0, 0.0, 3.0]),
    ([-2, 0, 2, 0, 2], [-3075.0, 0.0, -2.0, 1313.0, 0.0, -1.0]),
    ([3, 0, 2, 0, 2], [-2904.0, 0.0, 15.0, 1233.0, 0.0, 7.0]),
    ([0, -1, 0, 2, 0], [4348.0, 0.0, -10.0, -81.0, 0.0, 2.0]),
    ([1, -1, 2, 0, 2], [-2878.0, 0.0, 8.0, 1232.0, 0.0, 4.0]),
    ([0, 0, 0, 1, 0], [-4230.0, 0.0, 5.0, -20.0, 0.0, -2.0]),
    ([-1, -1, 2, 2, 2], [-2819.0, 0.0, 7.0, 1207.0, 0.0, 3.0]),
    ([-1, 0, 2, 0, 0], [-4056.0, 0.0, 5.0, 40.0, 0.0, -2.0]),
    ([0, -1, 2, 2, 2], [-2647.0, 0.0, 11.0, 1129.0, 0.0, 5.0]),
    ([-2, 0, 0, 0, 1], [-2294.0, 0.0, -10.0, 1266.0, 0.0, -4.0]),
    ([1, 1, 2, 0, 2], [2481.0, 0.0, -7.0, -1062.0, 0.0, -3.0]),
    ([2, 0, 0, 0, 1], [2179.0, 0.0, -2.0, -1129.0, 0.0, -2.0]),
    ([-1, 1, 0, 1, 0], [3276.0, 0.0, 1.0, -9.0, 0.0, 0.0]),
    ([1, 1, 0, 0, 0], [-3389.0, 0.0, 5.0, 35.0, 0.0, -2.0]),
    ([1, 0, 2, 0, 0], [3339.0, 0.0, -13.0, -107.0, 0.0, 1.0]),
    ([-1, 0, 2, -2, 1], [-1987.0, 0.0, -6.0, 1073.0, 0.0, -2.0]),
    ([1, 0, 0, 0, 2], [-1981.0, 0.0, 0.0, 854.0, 0.0, 0.0]),
    ([-1, 0, 0, 1, 0], [4026.0, 0.0, -353.0, -553.0, 0.0, -139.0]),
    ([0, 0, 2, 1, 2], [1660.0, 0.0, -5.0, -710.0, 0.0, -2.0]),
    ([-1, 0, 2, 4, 2], [-1521.0, 0.0, 9.0, 647.0, 0.0, 4.0]),
    ([-1, 1, 0, 1, 1], [1314.0, 0.0, 0.0, -700.0, 0.0, 0.0]),
    ([0, -2, 2, -2, 1], [-1283.0, 0.0, 0.0, 672.0, 0.0, 0.0]),
    ([1, 0, 2, 2, 1], [-1331.0, 0.0, 8.0, 663.0, 0.0, 4.0]),
    ([-2, 0, 2, 2, 2], [1383.0, 0.0, -2.0, -594.0, 0.0, -2.0]),
    ([-1, 0, 0, 0, 2], [1405.0, 0.0, 4.0, -610.0, 0.0, 2.0]),
    ([1, 1, 2, -2, 2], [1290.0, 0.0, 0.0, -556.0, 0.0, 0.0]),
];

#[cfg(test)]
// Expected values are copied digit for digit from ERFA's own test suite
// (t_erfa_c.c), so they keep its precision and grouping.
#[allow(
    clippy::excessive_precision,
    clippy::inconsistent_digit_grouping,
    clippy::needless_range_loop
)]
mod tests {
    use super::*;

    // Reference values are ERFA's own validation suite (t_erfa_c.c).

    #[test]
    fn era00_matches_erfa() {
        let v = era00(Ut(2_400_000.5 + 54_388.0));
        assert!((v - 0.4022837240028158102).abs() < 1e-12);
    }

    #[test]
    fn gmst06_matches_erfa() {
        let jd = 2_400_000.5 + 53_736.0;
        assert!((gmst06(Ut(jd), centuries(jd)) - 1.754174971870091203).abs() < 1e-12);
    }

    #[test]
    fn nut00b_matches_erfa() {
        let (dpsi, deps) = nut00b(centuries(2_400_000.5 + 53_736.0));
        assert!((dpsi - -0.9632552291148362783e-5).abs() < 1e-13);
        assert!((deps - 0.4063197106621159367e-4).abs() < 1e-13);
    }

    #[test]
    fn npb_close_to_erfa_pnm06a() {
        // pnm06a uses the full IAU 2000A nutation; 2000B differs by ~1 mas
        // (5e-9 rad), so elements agree to ~1e-8.
        let jd = 2_400_000.5 + 50_123.9999;
        let eo = EarthOrientation::at(Tt(jd), Ut(jd));
        let want = [
            [
                0.9999995832794205484,
                0.8372382772630962111e-3,
                0.3639684771140623099e-3,
            ],
            [
                -0.8372533744743683605e-3,
                0.9999996486492861646,
                0.4132905944611019498e-4,
            ],
            [
                -0.3639337469629464969e-3,
                -0.4163377605910663999e-4,
                0.9999999329094260057,
            ],
        ];
        for i in 0..3 {
            for j in 0..3 {
                assert!((eo.npb[i][j] - want[i][j]).abs() < 1e-8, "[{i}][{j}]");
            }
        }
    }
}
