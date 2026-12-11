# Architecture

Umbra is one crate with a library (`umbra`) and a thin command-line binary (`umbra`). About 3,500 lines of library code including unit tests, no `unsafe`, five dependencies: `rayon` for the map grid, `serde`/`serde_json` for `--json` and GeoJSON, `thiserror` for the error type, and `clap` for the command line.

## Data flow

```text
            ┌──────────┐   ┌────────────┐   ┌──────────┐
 .bsp file ─►   spk    ├──►  ephemeris  ├──►  frames   │
            │ DAF, SPK │   │ light time, │   │ IAU 2006 │
            │ type 2   │   │ aberration  │   │ /2000B   │
            └──────────┘   └─────┬──────┘   └────┬─────┘
                                 │  SunMoon      │ EarthOrientation
                                 ▼               │
   time (TT, UT1, ΔT) ──►  ┌──────────────┐ ◄────┘
                           │  besselian   │  fit 8 polynomials, measure residual
                           └──────┬───────┘
                 ┌────────────────┼──────────────────┐
                 ▼                ▼                  ▼
           ┌──────────┐    ┌────────────┐     ┌────────────┐
           │  local   │    │    path    │     │   search   │
           │ contacts │    │ centre,    │     │ new Moons, │
           │ magnitude│    │ limits,    │     │ refit near │
           └────┬─────┘    │ greatest   │     │ greatest   │
                │          └─────┬──────┘     └────────────┘
                ▼                ▼
           ┌──────────────────────────┐
           │ render (SVG), geojson    │
           └──────────────────────────┘
       geo (WGS 84, Vincenty) and roots (Brent) are used throughout.
```

## Modules

| Module | Responsibility | Key types |
|---|---|---|
| `spk` | Parse NASA's DAF container and SPK type-2 (Chebyshev position) segments; evaluate position and velocity with Clenshaw's recurrence; write trimmed copies | `Spk`, `Segment` |
| `time` | Julian dates on the TT and UT scales, ΔT models, calendar parsing and formatting | `Tt`, `Ut`, `DeltaT` |
| `frames` | ICRS to true-of-date rotation and sidereal time | `EarthOrientation` |
| `ephemeris` | Geocentric Sun and Moon vectors in either convention | `Ephemeris`, `SunMoon` |
| `besselian` | Instantaneous elements, polynomial fit, evaluation and rates | `Besselian`, `Elements`, `FitOptions` |
| `local` | One observer: contacts, maximum, magnitude, obscuration, Sun altitude | `Circumstances`, `Event` |
| `path` | Central line, northern and southern limits, width, duration, greatest eclipse, type | `PathPoint`, `Greatest`, `EclipseKind` |
| `search` | Find eclipses near a date or in a range | `Found` |
| `geo` | WGS 84 constants, geodetic conversions, Vincenty distance | `Observer`, `LatLon` |
| `roots` | Brent root finding and minimisation, sign-change bracketing | functions |
| `render` | Global magnitude grid (parallel), marching-squares contours, SVG map | `MapInput`, `MagnitudeGrid` |
| `geojson` | Path export, split at the antimeridian | functions |

## Principles

Each physical model names the reference it follows and is tested against numbers from an independent implementation ([VALIDATION.md](VALIDATION.md)). Approximations are measured rather than assumed: the Besselian fit reports its own residual, and the CLI prints it.

Library code returns `Result<_, umbra::Error>`; `unwrap` and `expect` are linted outside tests. Corrupt or truncated ephemeris files are rejected with a message, and every read is bounds-checked. The library reads only the file it is given and has no network code.

There is no astronomy, linear-algebra or SPICE dependency. The numerical pieces (Chebyshev evaluation, QR, Brent's method, Vincenty) are each a few dozen lines.

## Decisions

Recorded in [docs/adr](adr):

1. [Parse SPK files directly](adr/0001-own-spk-parser.md)
2. [Port the IAU frame models from ERFA](adr/0002-frames-from-erfa.md)
3. [Use apparent places for the shadow axis](adr/0003-apparent-places.md)
4. [Fit degree-5 polynomials by QR and measure the residual](adr/0004-besselian-fit.md)
5. [Solve limits as a 1-D root and measure width perpendicular to the track](adr/0005-limits-and-width.md)
6. [Commit a trimmed ephemeris as the test fixture](adr/0006-trimmed-fixture.md)
