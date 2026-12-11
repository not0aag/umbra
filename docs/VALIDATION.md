# Validation

Every number on this page is produced by `cargo test -- --nocapture` (the `tests/validation.rs` suite prints each difference before asserting on it), except the ephemeris cross-check, which is `scripts/crosscheck.py`. Expected values are copied from the sources named below; provenance and retrieval dates are in [tests/data/README.md](../tests/data/README.md).

Sign convention: Umbra minus reference.

## 1. Ephemeris and Earth orientation

Compared with Skyfield (astrometric positions, true equator and equinox of date) and pyERFA `gst06a`, on 44 random dates between 1900 and 2050, full DE421:

| Quantity | Largest difference |
|---|---|
| Sun direction | 1.4 mas |
| Moon direction | 1.9 mas (under 2 m at the Moon's distance projected to the ground) |
| Distances | 0.9 m |
| Greenwich apparent sidereal time | 3.4 mas (Umbra uses IAU 2000B nutation and omits the < 3 mas complementary terms; `gst06a` uses the full IAU 2000A model) |

The frame code is also unit-tested against the reference values in ERFA's own test program.

## 2. Besselian fit

Degree-5 polynomials fitted over ±4 h reproduce freshly computed elements at the midpoints between fit samples to 3.1 × 10⁻⁹ Earth radii (2 cm) for 2024-04-08. The test suite requires under 10⁻⁷.

## 3. NASA path tables

Source: F. Espenak, NASA GSFC, path tables for 2017-08-21 (ΔT = 68.4 s) and 2024-04-08 (ΔT = 70.6 s); Umbra runs with the same ΔT. The two tables were computed from different ephemerides, as their pages state, and that decides how closely Umbra can agree:

| | 2017-08-21 | 2024-04-08 |
|---|---|---|
| NASA's ephemeris | JPL DE405 | VSOP87 / ELP2000-85 (analytic) |
| Rows compared | 5 (15 points) | 6 (18 points) |
| Central line and limits, worst point | 0.13 km | 1.17 km |
| Moon/Sun ratio | ≤ 0.0004 | ≤ 0.0005 |
| Sun altitude | ≤ 0.5° (table prints whole degrees) | ≤ 0.5° |
| Path width | −0.5 to +0.4 km (table prints whole km) | −0.4 to +0.4 km |
| Central duration | −0.2 to 0.0 s | −0.2 to −0.1 s |
| Greatest eclipse, time / place | 0.0 s / 0.04 km | +0.5 s / 0.50 km |
| Ends of the central line (sunrise, sunset) | 2.1 km, 2.1 km | 1.9 km, 2.3 km |
| Test tolerance on positions | 0.3 km | 1.3 km |

Against the DE405-based table every point is within 0.13 km, which is the precision of the table itself (it prints 0.1′ of arc, about 0.19 km). Against the 2024 table the differences are almost entirely east–west and nearly the same at every row: NASA's track lies 0.54–1.17 km east of Umbra's, largest at the sunrise end. A shape error in Umbra would not look like that; a difference between lunar theories would. The ends of the central line, where the shadow axis just grazes the Earth, are tested to 5 km because a tiny change in the axis moves a grazing intersection a long way.

## 4. NASA decade catalogue, 2021–2030

Source: F. Espenak, NASA GSFC, "Solar Eclipses: 2021 to 2030". Umbra searches the whole decade and is compared with all 22 eclipses, using NASA's ΔT for each.

| Quantity | Result | Tolerance |
|---|---|---|
| Eclipse found on the same date | 22 of 22, no extra | exact |
| Type (total, annular, hybrid, partial) | 22 of 22 | exact |
| Time of greatest eclipse (TD) | −0.2 to +1.2 s | 2 s |
| Magnitude | within 0.0005 | 0.0011 (catalogue prints 3 decimals) |
| Central duration | within 0.6 s | 1.6 s (catalogue prints whole seconds) |

## 5. U.S. Naval Observatory, local circumstances

Source: USNO Astronomical Applications API, solar eclipse local circumstances, height 0 m, using the ΔT the API reports. Six places: Dallas, Toronto (partial), Montreal (2024); Nashville (2017); Albuquerque (2023, annular); Valladolid (2026, the Sun sets during the eclipse).

| Quantity | Result | Tolerance |
|---|---|---|
| First contact C1 | −1.0 to −0.7 s | 3 s |
| Last contact C4 | +0.8 to +1.1 s | 3 s |
| Maximum | +0.9 to +1.0 s | 2 s |
| Second and third contact | within 2.7 s | 4 s |
| Duration of totality or annularity | −5.3 to +2.2 s | 7 s |
| Magnitude | within 0.0007 | 0.0015 |
| Kind (partial, total, annular) and Sun below the horizon at Valladolid's C4 | all agree | exact |

Two patterns are visible and not fully explained:

- Maximum is 1.0 s later than USNO's everywhere, and C1 and C4 sit about 1 s either side. A uniform offset like this points to a convention difference, for example in how the API applies its ΔT, rather than to geometry. It is well inside the tolerance, and it is recorded here rather than tuned away.
- Durations of totality differ by up to 5 s, which is a matter of the lunar radius used for the umbra. USNO's durations fall between the ones Umbra gets with its umbral k = 0.272281 and with the mean k = 0.2725076, which suggests USNO uses a single radius between them.

The USNO values in the tests were copied from the API's responses on 2026-12-11 rather than saved as raw files. As a check on the copying, C3 − C2 matches the stated duration to 0.1 s in every case.

## 6. Internal consistency

- An observer on the central line gets a longer totality than one halfway to the limit, who gets more than one 90% of the way; 2% beyond the limit there is none.
- Night-side places get no visible eclipse; places far outside the penumbra get nothing.
- Truncated and randomly corrupted copies of the ephemeris (2,500 variants, `tests/robustness.rs`) give errors, never panics.
- A search outside the ephemeris's coverage, a date with no eclipse nearby and a file that is not an SPK ephemeris each return an error rather than panicking.
- Apparent and geometric conventions differ by 0.3–1 km, as the analysis in [METHODOLOGY.md](METHODOLOGY.md#why-aberration-belongs-in-the-shadow) predicts.
- The trimmed 1 MB test ephemeris gives byte-identical `list --json` output to the full DE421 file over February 2017 to December 2030.

## What is not validated

- Dates outside 2017–2030, for whole eclipses: the frames and positions are cross-checked over 1900–2050, but the eclipse geometry is only compared with published tables in this window.
- Ephemerides other than DE421.
- Hybrid eclipses' path tables. The 2023 hybrid is checked in the catalogue (type, time, magnitude, duration) but not row by row.
- Real observations. All references are predictions. NASA notes that the lunar limb profile shifts real limits by about 1–3 km and durations by 1–3 s.
