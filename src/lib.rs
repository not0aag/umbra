//! # Umbra
//!
//! Solar eclipse computation from JPL planetary ephemerides.
//!
//! Umbra reads a JPL DE ephemeris (SPK file), computes the geometry of the
//! Moon's shadow (the *Besselian elements*) and from them derives what an
//! observer anywhere on Earth sees: contact times, magnitude, obscuration,
//! and the central line and limits of the path of totality or annularity.
//!
//! The pipeline, one module per step:
//!
//! 1. [`spk`]: parse the binary ephemeris (NAIF DAF/SPK, Chebyshev type 2).
//! 2. [`ephemeris`]: light-time corrected geocentric Sun and Moon.
//! 3. [`frames`]: precession, nutation and sidereal time (IAU 2006/2000B).
//! 4. [`besselian`]: the shadow-axis frame and its polynomial elements.
//! 5. [`local`]: circumstances for one observer.
//! 6. [`path`]: greatest eclipse, central line, northern/southern limits.
//! 7. [`search`]: finding eclipses in a date range.
//! 8. [`geojson`], [`render`]: output.
//!
//! # Example
//!
//! ```
//! use umbra::besselian::FitOptions;
//! use umbra::ephemeris::Ephemeris;
//! use umbra::geo::Observer;
//! use umbra::local::circumstances;
//! use umbra::search::eclipse_near;
//! use umbra::spk::Spk;
//! use umbra::time::{DeltaT, Ut};
//!
//! // A 1 MB slice of JPL DE421 (2017–2030) ships with the tests.
//! let spk = Spk::open(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/de421-2017-2030.bsp"))?;
//! let eph = Ephemeris::new(spk)?;
//! let eclipse = eclipse_near(&eph, Ut::parse("2024-04-08T12:00")?, DeltaT::Model, FitOptions::default())?;
//!
//! let dallas = Observer::new(32.78, -96.80, 0.0)?;
//! let seen = circumstances(&eclipse.besselian, &dallas)?.ok_or(umbra::Error::NoEclipse("Dallas".into()))?;
//! let totality = seen.central_duration_s.unwrap_or(0.0);
//! assert!(totality > 220.0 && totality < 240.0); // USNO: 3m51.9s
//! # Ok::<(), umbra::Error>(())
//! ```

pub mod besselian;
pub mod ephemeris;
pub mod frames;
pub mod geo;
pub mod geojson;
pub mod local;
pub mod path;
pub mod render;
pub mod roots;
pub mod search;
pub mod spk;
pub mod time;

/// Everything that can go wrong in Umbra.
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// The ephemeris file is missing, unreadable, or malformed.
    #[error("ephemeris error: {0}")]
    Ephemeris(String),
    /// A requested instant or place lies outside what the data covers.
    #[error("out of range: {0}")]
    OutOfRange(String),
    /// User input could not be interpreted.
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// No eclipse matches the request.
    #[error("no eclipse: {0}")]
    NoEclipse(String),
    /// A numerical method did not converge.
    #[error("numerical failure: {0}")]
    Numerical(String),
    /// Filesystem error.
    #[error("I/O error: {0}")]
    Io(String),
}
