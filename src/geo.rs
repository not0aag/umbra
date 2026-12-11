//! The Earth ellipsoid, observers, and distances on it.
//!
//! Coordinates are **geodetic** latitude and **east-positive** longitude on
//! WGS 84, the datum NASA's path tables state they use. Heights are metres
//! above the ellipsoid.

use crate::Error;

/// WGS 84 equatorial radius, km.
pub const EARTH_RADIUS_KM: f64 = 6378.137;
/// WGS 84 flattening.
pub const FLATTENING: f64 = 1.0 / 298.257_223_563;
/// First eccentricity squared, e² = f(2 − f).
pub const E2: f64 = FLATTENING * (2.0 - FLATTENING);

/// A place on Earth.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
pub struct Observer {
    /// Geodetic latitude, degrees, north positive.
    pub lat_deg: f64,
    /// Longitude, degrees, east positive.
    pub lon_deg: f64,
    /// Height above the ellipsoid, metres.
    pub height_m: f64,
}

impl Observer {
    /// Creates an observer, validating ranges.
    ///
    /// ```
    /// let toronto = umbra::geo::Observer::new(43.65, -79.38, 76.0)?;
    /// assert!(umbra::geo::Observer::new(91.0, 0.0, 0.0).is_err());
    /// # Ok::<(), umbra::Error>(())
    /// ```
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for latitudes outside ±90°, non-finite values,
    /// or heights outside −500 m … 10 km.
    pub fn new(lat_deg: f64, lon_deg: f64, height_m: f64) -> Result<Observer, Error> {
        if !(lat_deg.is_finite() && lon_deg.is_finite() && height_m.is_finite()) {
            return Err(Error::InvalidInput("coordinates must be finite numbers".into()));
        }
        if !(-90.0..=90.0).contains(&lat_deg) {
            return Err(Error::InvalidInput(format!("latitude {lat_deg} is outside -90..90")));
        }
        if !(-500.0..=10_000.0).contains(&height_m) {
            return Err(Error::InvalidInput(format!(
                "height {height_m} m is outside -500..10000"
            )));
        }
        let lon_deg = (lon_deg + 180.0).rem_euclid(360.0) - 180.0;
        Ok(Observer {
            lat_deg,
            lon_deg,
            height_m,
        })
    }

    /// Geocentric components (ρ sin φ′, ρ cos φ′) in Earth equatorial radii
    /// (Meeus, *Astronomical Algorithms*, ch. 11).
    pub fn rho_sin_cos(&self) -> (f64, f64) {
        let phi = self.lat_deg.to_radians();
        let ba = 1.0 - FLATTENING;
        let u = (ba * phi.tan()).atan();
        let h = self.height_m / (EARTH_RADIUS_KM * 1000.0);
        (ba * u.sin() + h * phi.sin(), u.cos() + h * phi.cos())
    }
}

/// Converts a point given in the "flattened" auxiliary latitude used by the
/// shadow-axis intersection back to geodetic latitude.
pub fn geodetic_from_reduced(phi1: f64) -> f64 {
    (phi1.tan() / (1.0 - E2).sqrt()).atan()
}

/// Geodesic distance in km between two points on WGS 84 using Vincenty's
/// inverse formula; falls back to a spherical estimate for nearly antipodal
/// points where Vincenty does not converge.
pub fn distance_km(lat1: f64, lon1: f64, lat2: f64, lon2: f64) -> f64 {
    let a = EARTH_RADIUS_KM;
    let f = FLATTENING;
    let b = a * (1.0 - f);
    let l = (lon2 - lon1).to_radians();
    let u1 = ((1.0 - f) * lat1.to_radians().tan()).atan();
    let u2 = ((1.0 - f) * lat2.to_radians().tan()).atan();
    let (su1, cu1) = u1.sin_cos();
    let (su2, cu2) = u2.sin_cos();
    let mut lam = l;
    for _ in 0..200 {
        let (sl, cl) = lam.sin_cos();
        let ss = ((cu2 * sl).powi(2) + (cu1 * su2 - su1 * cu2 * cl).powi(2)).sqrt();
        if ss == 0.0 {
            return 0.0;
        }
        let cs = su1 * su2 + cu1 * cu2 * cl;
        let sigma = ss.atan2(cs);
        let sa = cu1 * cu2 * sl / ss;
        let c2a = 1.0 - sa * sa;
        let c2sm = if c2a != 0.0 { cs - 2.0 * su1 * su2 / c2a } else { 0.0 };
        let c = f / 16.0 * c2a * (4.0 + f * (4.0 - 3.0 * c2a));
        let prev = lam;
        lam = l + (1.0 - c) * f * sa * (sigma + c * ss * (c2sm + c * cs * (-1.0 + 2.0 * c2sm * c2sm)));
        if (lam - prev).abs() < 1e-12 {
            let u2b = c2a * (a * a - b * b) / (b * b);
            let aa = 1.0 + u2b / 16384.0 * (4096.0 + u2b * (-768.0 + u2b * (320.0 - 175.0 * u2b)));
            let bb = u2b / 1024.0 * (256.0 + u2b * (-128.0 + u2b * (74.0 - 47.0 * u2b)));
            let ds = bb
                * ss
                * (c2sm
                    + bb / 4.0
                        * (cs * (-1.0 + 2.0 * c2sm * c2sm)
                            - bb / 6.0 * c2sm * (-3.0 + 4.0 * ss * ss) * (-3.0 + 4.0 * c2sm * c2sm)));
            return b * aa * (sigma - ds);
        }
    }
    // Spherical fallback (mean radius).
    let (p1, p2) = (lat1.to_radians(), lat2.to_radians());
    let h = ((p2 - p1) / 2.0).sin().powi(2) + p1.cos() * p2.cos() * (l / 2.0).sin().powi(2);
    2.0 * 6371.0088 * h.sqrt().asin()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vincenty_reference_cases() {
        // One degree of latitude at the equator on WGS 84: 110.574 km.
        assert!((distance_km(0.0, 0.0, 1.0, 0.0) - 110.574).abs() < 0.001);
        // One degree of longitude on the equator: 2πa/360 = 111.3195 km.
        assert!((distance_km(0.0, 10.0, 0.0, 11.0) - 111.3195).abs() < 0.001);
        // Symmetry and antimeridian.
        let d1 = distance_km(10.0, 179.5, 10.0, -179.5);
        let d2 = distance_km(10.0, -179.5, 10.0, 179.5);
        assert!((d1 - d2).abs() < 1e-9 && (d1 - 109.6).abs() < 0.5);
        // Nearly antipodal falls back without NaN.
        assert!(distance_km(0.0, 0.0, 0.5, 179.7).is_finite());
    }

    #[test]
    fn rho_at_pole_and_equator() {
        let (s, c) = Observer::new(0.0, 0.0, 0.0).unwrap().rho_sin_cos();
        assert!(s.abs() < 1e-15 && (c - 1.0).abs() < 1e-15);
        let (s, c) = Observer::new(90.0, 0.0, 0.0).unwrap().rho_sin_cos();
        assert!((s - (1.0 - FLATTENING)).abs() < 1e-12 && c.abs() < 1e-12);
    }

    #[test]
    fn longitude_is_normalised() {
        assert_eq!(Observer::new(0.0, 190.0, 0.0).unwrap().lon_deg, -170.0);
        assert!(Observer::new(f64::NAN, 0.0, 0.0).is_err());
    }
}
