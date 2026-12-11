# Umbra

[![CI](https://github.com/not0aag/umbra/actions/workflows/ci.yml/badge.svg)](https://github.com/not0aag/umbra/actions/workflows/ci.yml)

Umbra predicts solar eclipses. It reads NASA JPL's binary planetary ephemeris, works out where the Moon's shadow falls, and from that gives contact times to the second, how much of the Sun is covered, and where the path of totality runs. Its paths agree with NASA's published tables to about a kilometre.

<p align="center"><img src="docs/img/2024-04-08.svg" alt="Map of the total solar eclipse of 8 April 2024 computed by Umbra: the path of totality across Mexico, the United States and Canada, with contours of partial-eclipse magnitude" width="100%"></p>

*The 8 April 2024 eclipse, drawn by `umbra map 2024-04-08`. White band: path of totality, with half-hourly positions of the shadow. Orange lines: the deepest partial eclipse visible from each place.*

## Why

Umbra doesn't start from published Besselian elements or from another eclipse program. It computes everything itself from the Chebyshev coefficients in the JPL file, with no SPICE toolkit, astronomy crate or network access, and uses NASA and USNO results only as test references.

## Try it

```console
$ cargo install --git https://github.com/not0aag/umbra
$ export UMBRA_EPHEMERIS=path/to/de421.bsp   # see "Ephemeris" below
$ umbra where 2024-04-08 --lat 45.50 --lon -73.57
2024-04-08 18:17:15.4  total    γ +0.3431  mag 1.0565  at  25°17.4′N 104°07.7′W  4m27.9s  197 km wide
At  45°30.0′N  73°34.2′W: total eclipse, magnitude 1.002, 100.0% of the Sun covered
  partial begins (C1)     18:14:21.5 UT   Sun alt  48.5°  az 210.1°
  totality begins (C2)    19:26:45.4 UT   Sun alt  40.1°  az 232.4°
  maximum                 19:27:27.0 UT   Sun alt  40.0°  az 232.6°
  totality ends (C3)      19:28:08.3 UT   Sun alt  39.9°  az 232.8°
  partial ends (C4)       20:36:46.3 UT   Sun alt  29.4°  az 249.1°
  totality lasts 1m22.8s
```

```console
$ umbra list --from 2026-01-01 --to 2028-01-01
2026-02-17 12:11:50.6  annular  γ -0.9743  mag 0.9630  at  64°43.1′S  86°45.4′E  2m19.7s  635 km wide
2026-08-12 17:45:50.3  total    γ +0.8977  mag 1.0386  at  65°13.4′N  25°12.9′W  2m18.1s  293 km wide
2027-02-06 15:59:32.0  annular  γ -0.2952  mag 0.9281  at  31°18.2′S  48°27.2′W  7m50.9s  282 km wide
2027-08-02 10:06:34.1  total    γ +0.1421  mag 1.0790  at  25°30.2′N  33°11.8′E  6m22.4s  258 km wide
```

Other commands:

| Command | What it gives you |
|---|---|
| `umbra path <date> [--step 10] [--geojson out.json]` | NASA-style path table: northern and southern limits, central line, Sun altitude, width, duration; optional GeoJSON for QGIS or web maps |
| `umbra map <date> -o map.svg` | the map above, for any eclipse |
| `umbra elements <date>` | the Besselian elements as polynomials, with their measured fit error |
| `umbra trim --from … --to … -o small.bsp` | a cut-down ephemeris with only the Sun, Moon and Earth |

Every command takes `--json` and `--delta-t <s>`. Without `--delta-t`, ΔT comes from the Espenak–Meeus model (74.0 s for the 2024 example above); for a past eclipse, the measured value gives better times.

### Ephemeris

Umbra needs a JPL DE ephemeris in SPK format. DE421 (16 MB, 1900–2050) is the one used for development: download `de421.bsp` from JPL's [planetary ephemeris directory](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/). Other DE files with type-2 segments should work but have not been tested. A 1 MB slice of DE421 covering 2017–2030 is in [`tests/data`](tests/data) and is enough to try every example in this README.

## How accurate is it?

Measured by the test suite against published predictions computed independently with other ephemerides and software. Full tables, tolerances and caveats are in [docs/VALIDATION.md](docs/VALIDATION.md).

| Compared with | Quantity | Largest difference |
|---|---|---|
| NASA path table 2017 (JPL DE405 ephemeris; 5 times, 15 points) | central line and both limits | 0.13 km |
| NASA path table 2024 (VSOP87/ELP2000-85 theories; 6 times, 18 points) | central line and both limits | 1.17 km, a uniform east–west offset |
| both tables | path width / duration on the central line | 0.5 km / 0.2 s |
| NASA catalogue, all 22 eclipses of 2021–2030 | type (total, annular, hybrid, partial) | all agree |
| | time of greatest eclipse / magnitude / central duration | 1.2 s / 0.0005 / 0.6 s |
| U.S. Naval Observatory API, 6 places, 4 eclipses | first and last contact / maximum | 1.1 s / 1.0 s |
| | start and end of totality or annularity | 2.7 s |
| Skyfield + pyERFA, 44 random dates 1900–2050 | Sun and Moon directions / sidereal time | 1.9 mas / 3.4 mas |

NASA's tables note that the mountains and valleys on the Moon's edge, which neither they nor Umbra model, shift the real limits by about 1–3 km and durations by 1–3 s. That is larger than every difference above. The 2024 offset comes from the analytic lunar theory used for that table; against the DE405-based 2017 table the agreement is ten times closer.

## How it works

```text
de421.bsp ─► spk ─► ephemeris ─► frames ─► besselian ─┬─► local   (one observer)
 (binary)   DAF/     light time,   IAU 2006   shadow     ├─► path    (central line, limits)
            Chebyshev  aberration  precession, axis +    ├─► search  (eclipses in a range)
                       Sun, Moon   2000B nutation, cones └─► render, geojson
```

1. [`spk`](src/spk.rs) parses NASA's DAF container and evaluates Chebyshev polynomials with Clenshaw's recurrence, with bounds checks on every read.
2. [`ephemeris`](src/ephemeris.rs) gives geocentric Sun and Moon positions, corrected for light travel time and annual aberration.
3. [`frames`](src/frames.rs) rotates them into the true equator of date (IAU 2006 precession, IAU 2000B nutation) and computes Greenwich sidereal time. These routines follow ERFA, the BSD-licensed edition of the IAU's SOFA library, and are tested against ERFA's own test values.
4. [`besselian`](src/besselian.rs) projects everything onto the *fundamental plane* through the Earth's centre, perpendicular to the shadow axis. In that frame an eclipse is eight slowly varying numbers. Umbra fits them with polynomials by Householder least squares and then measures the fit error instead of assuming it (about 3 × 10⁻⁹ Earth radii, or 2 cm).
5. [`local`](src/local.rs) finds contacts with a bracketed sign scan plus Brent's method, and computes magnitude and obscuration.
6. [`path`](src/path.rs) intersects the shadow axis with the WGS 84 ellipsoid for the central line. It finds the limits by solving for the point on the umbra's edge that slides along itself relative to the ground, which turns a 2-D search into a 1-D root.

Three details that the first version got wrong, or nearly wrong, are explained in [docs/METHODOLOGY.md](docs/METHODOLOGY.md): which "radius of the Moon" to use, why the path width is not the distance between the limits at one instant, and why leaving out aberration, which looks more "geometric", puts the shadow 0.6 km off at the Earth's surface.

## Performance

On a 4-vCPU cloud VM, release build: finding all 32 eclipses of 2017–2030 takes about 70 ms, and a global 1° magnitude map (64,800 local solutions, parallel with rayon) takes 0.5 s.

## Limitations

The Moon is treated as a smooth sphere, as in NASA's tables. Mountains and valleys on its edge move the real limits by about 1 to 3 km and contact times by 1 to 3 s, which is more than any difference in the accuracy table.

ΔT for future dates is a forecast. Each second of error in ΔT moves the whole track about 0.46 km east or west at the equator, so pass `--delta-t` when you have a better value.

There is no atmospheric refraction: Sun altitudes are geometric, and near sunrise or sunset the moment the eclipsed Sun appears or disappears can be off by a few minutes. UTC is treated as UT1 (under 0.9 s apart), and dates are limited to the ephemeris file's range, 1900 to 2050 for DE421.

## Development

```console
cargo test                  # 46 tests: unit, validation against NASA and USNO, damaged files, doc examples
cargo clippy --all-targets -- -D warnings
python3 scripts/crosscheck.py de421.bsp dump.txt  # optional: Skyfield + pyERFA comparison, see the script
```

The architecture and design decisions are in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) and [docs/adr](docs/adr).

## Acknowledgements

Eclipse predictions used for validation are by Fred Espenak, NASA's GSFC, and by the Astronomical Applications Department of the U.S. Naval Observatory. Planetary positions are from JPL's DE421. Precession and nutation follow ERFA (BSD 3-clause; see [THIRD_PARTY.md](THIRD_PARTY.md)). Land outlines are from Natural Earth (public domain).

## License

MIT or Apache-2.0, at your option.
