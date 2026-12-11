# Changelog

## [Unreleased]

### Added

- SPK (DAF, type 2) reader for JPL DE ephemerides, with `umbra trim` to cut a smaller file.
- IAU 2006 precession, IAU 2000B nutation and sidereal time, following ERFA.
- Besselian elements fitted as degree-5 polynomials with a measured residual.
- Local circumstances: contacts, maximum, magnitude, obscuration, Sun altitude and azimuth.
- Path of totality or annularity: central line, limits, width, duration, greatest eclipse, eclipse type.
- Eclipse search over a date range.
- SVG maps with partial-magnitude contours, and GeoJSON export.
- Command-line tool `umbra` with `list`, `where`, `path`, `map`, `elements` and `trim`, all with `--json`.
- Validation suite against NASA's path tables and decade catalogue and the U.S. Naval Observatory's API.
