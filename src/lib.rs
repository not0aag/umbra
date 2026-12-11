//! # Umbra
//!
//! Solar eclipse computation from JPL planetary ephemerides.
//!
//! Umbra reads a JPL DE ephemeris (SPK file), computes the geometry of the
//! Moon's shadow (the *Besselian elements*) and from them derives what an
//! observer anywhere on Earth sees: contact times, magnitude, obscuration,
//! and the central line and limits of the path of totality or annularity.
//!

pub mod besselian;
pub mod ephemeris;
pub mod frames;
pub mod geo;
pub mod local;
pub mod path;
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
