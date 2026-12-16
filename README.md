<p align="center">
  <img src="docs/img/banner.png" alt="umbra: solar eclipses from NASA's raw ephemeris, with paths that match NASA's own. On the right, the Earth on 8 April 2024 as the Sun saw it, with the Moon's shadow over Mexico and the path of totality drawn in orange across North America." width="100%">
</p>

<p align="center">
  <a href="https://github.com/not0aag/umbra/actions/workflows/ci.yml"><img src="https://github.com/not0aag/umbra/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="https://www.rust-lang.org"><img src="https://img.shields.io/badge/rust-1.85%2B-orange" alt="Rust 1.85 or newer"></a>
  <a href="Cargo.toml"><img src="https://img.shields.io/badge/unsafe-forbidden-success" alt="No unsafe code"></a>
  <a href="docs/VALIDATION.md"><img src="https://img.shields.io/badge/validated-NASA%20%7C%20USNO-1f6feb" alt="Validated against NASA and the U.S. Naval Observatory"></a>
  <a href="#licence"><img src="https://img.shields.io/badge/licence-MIT%20or%20Apache--2.0-blue" alt="MIT or Apache 2.0"></a>
</p>

<p align="center">
  <img src="docs/img/numbers.svg" alt="0.13 km worst path point against NASA's 2017 table, which used the same JPL ephemeris; 22 of 22 eclipses of 2021 to 2030 given the right type; 2.7 s worst contact time against the U.S. Naval Observatory; 75 ms to find all 32 eclipses of 2017 to 2030" width="100%">
</p>

<p align="center"><b><a href="https://not0aag.github.io/try/umbra">Try it in your browser</a></b>: pick an eclipse and a spot on the map, and this library, compiled to WebAssembly, works out the contact times in the page.</p>

Umbra predicts solar eclipses. Give it a date and a place and it tells you when the Moon starts
to cover the Sun, how much of it is hidden, whether you are inside the path of totality, and to
the second when it gets dark. Give it a date alone and it draws the path across the Earth.

It works everything out from the raw data NASA's Jet Propulsion Laboratory publishes for the
positions of the Sun and Moon: no astronomy library, no published eclipse tables, no network.
NASA's and the U.S. Naval Observatory's predictions are used only to test it, and its path of
totality for 2017 lands within 130 metres of NASA's.

<p align="center">
  <img src="docs/img/shadow.gif" alt="Animation of the Earth on 8 April 2024 as the Sun saw it, every four minutes. A soft dark patch, the Moon's partial shadow, enters over the Pacific, crosses Mexico, the United States and Canada, and leaves over the Atlantic. A small orange ring marks the total shadow and an orange line traces the path it leaves behind." width="70%">
  <br>
  <sub>The eclipse of 8 April 2024 as the Sun saw it. The soft patch is where part of the Sun is hidden, darker where more is. The orange ring marks the total shadow, which is about 200 km wide, and the line behind it is the path of totality. Every frame is computed by Umbra.</sub>
</p>

## What it computes

Ask about one place and you get the timeline, to a tenth of a second:

```console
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

Montreal was near the northern edge of the path, so it got 1 minute 23 seconds of totality
instead of the four and a half minutes on the centre line. This is what that afternoon looked
like from there, drawn from Umbra's numbers:

<p align="center">
  <img src="docs/img/montreal-sun.png" alt="Seven drawings of the Sun from Montreal between 18:18 and 20:32 UT on 8 April 2024: the Moon takes a small bite from the lower right, covers 22%, 60%, then all but a thin crescent at 97%, hides it completely at 19:27, then uncovers it toward the upper left, 41% and finally 2% hidden" width="100%">
  <br>
  <sub>Celestial north up and west to the right, as it looks facing the Sun. The Moon comes in from the lower right and leaves toward the upper left.</sub>
</p>

<p align="center">
  <img src="docs/img/montreal-curve.png" alt="Chart of the share of the Sun hidden at Montreal against time: it rises from 0% at 18:14 to 100% at 19:26, stays at 100% for under two minutes, and falls back to 0% at 20:36" width="100%">
  <br>
  <sub>Share of the Sun hidden at Montreal: about two hours and twenty minutes of partial eclipse around 83 seconds of totality.</sub>
</p>

Ask about a date and you get the path. This is `umbra map 2024-04-08`; the same command draws any
eclipse the data covers:

<p align="center"><img src="docs/img/2024-04-08.svg" alt="Map of the total solar eclipse of 8 April 2024 computed by Umbra: the path of totality across Mexico, the United States and Canada, with contours of partial-eclipse magnitude" width="100%"></p>

<sub>White band: the path of totality, with the shadow's position every half hour. Orange lines: the deepest partial eclipse visible from each place, from 0.2 to 0.8 of the Sun's width.</sub>

## A decade of eclipses

<table>
  <tr>
    <td width="50%"><img src="docs/img/2017-08-21.svg" alt="Map of the total eclipse of 21 August 2017 across the United States from Oregon to South Carolina"></td>
    <td width="50%"><img src="docs/img/2023-04-20.svg" alt="Map of the hybrid eclipse of 20 April 2023 over the Indian Ocean, Western Australia, Timor and Papua"></td>
  </tr>
  <tr>
    <td><sub>21 August 2017, total, coast to coast across the United States.</sub></td>
    <td><sub>20 April 2023, hybrid: total along the middle of the path and annular at its ends, where the Moon's shadow falls just short of the ground.</sub></td>
  </tr>
  <tr>
    <td><img src="docs/img/2023-10-14.svg" alt="Map of the annular eclipse of 14 October 2023 from Oregon through Texas, Central America, Colombia and Brazil"></td>
    <td><img src="docs/img/2026-08-12.svg" alt="Map of the total eclipse of 12 August 2026 from the Arctic over Greenland and Iceland to Spain, with the partial eclipse covering the north Atlantic and Europe"></td>
  </tr>
  <tr>
    <td><sub>14 October 2023, annular: the Moon too far away to cover the Sun, leaving a ring.</sub></td>
    <td><sub>12 August 2026, total, from the Arctic over Greenland and Iceland to Spain.</sub></td>
  </tr>
  <tr>
    <td><img src="docs/img/2027-08-02.svg" alt="Map of the total eclipse of 2 August 2027 from Spain and Morocco along North Africa to Egypt and Saudi Arabia"></td>
    <td><img src="docs/img/2030-06-01.svg" alt="Map of the annular eclipse of 1 June 2030 from North Africa across Greece, Turkey and Russia to Japan"></td>
  </tr>
  <tr>
    <td><sub>2 August 2027, total, with over six minutes of darkness near Luxor.</sub></td>
    <td><sub>1 June 2030, annular, from Algeria to Japan.</sub></td>
  </tr>
</table>

## How it works

<p align="center">
  <img src="docs/img/pipeline.svg" alt="Pipeline: the JPL file is read byte by byte; the Sun and Moon positions are corrected for light travel time and aberration; the Earth's tilt and spin are applied; the shadow is described by 8 numbers fitted to 2 cm; from those, local contact times for any town and the path with its limits, width and duration" width="100%">
</p>

NASA's file is in the binary format of JPL's SPICE toolkit. Umbra reads it without SPICE (`spk.rs`), with a bounds
check on every read, and evaluates the stored polynomials to get where the Sun and Moon are at
any moment. It then corrects for the time light takes to arrive and for the Earth's own motion,
and turns everything into the Earth's frame using the same tilt and wobble models astronomers
use (`frames.rs`, checked against ERFA's own test values).

What makes the rest fast is an idea from Friedrich Bessel in the nineteenth century. Look from
the Sun along the line through the Moon, and the whole eclipse becomes a flat picture: a disc
for the Earth and two circles for the Moon's shadow. Eight slowly changing numbers describe that
picture. Umbra fits them once per eclipse and measures how well the fit holds, about 2 cm at the
Earth's surface. After that, a contact time for a town is a search in one variable (`local.rs`),
and the path of totality is where the shadow's axis and edges meet the real, slightly squashed
Earth (`path.rs`).

Three things the first version got wrong, or nearly wrong, are written up in
[docs/METHODOLOGY.md](docs/METHODOLOGY.md): which radius of the Moon to use, why the path's width
is not the distance between its edges at one moment, and why leaving out the correction for the
Earth's motion puts the shadow 600 m off. The formulas are there too.

## How accurate is it?

<p align="center">
  <img src="docs/img/validation.png" alt="Three dot plots. Left: distance between Umbra's path points and NASA's, 15 points from the 2017 table all within 0.13 km, 18 points from the 2024 table between 0.55 and 1.17 km, all left of a shaded band from 1 to 3 km showing how far lunar mountains move the real limits. Middle: time of greatest eclipse against NASA's catalogue for 22 eclipses, all between minus 0.2 and plus 1.2 seconds. Right: 21 contact times against the U.S. Naval Observatory, all within 2.7 seconds." width="100%">
  <br>
  <sub>Every dot is a difference the test suite prints and then checks. Made by <code>scripts/readme_images.py</code> from the output of <code>cargo test --test validation -- --nocapture</code>.</sub>
</p>

| Compared with | What | Largest difference |
|---|---|---|
| NASA path table, 2017 (made from a JPL ephemeris) | central line and both limits, 15 points | 0.13 km |
| NASA path table, 2024 (made from an older analytic Moon theory) | central line and both limits, 18 points | 1.17 km |
| NASA catalogue, all 22 eclipses of 2021 to 2030 | type of eclipse | none wrong |
| | time of greatest eclipse / central duration | 1.2 s / 0.6 s |
| U.S. Naval Observatory, 6 places, 4 eclipses | contact times | 2.7 s |
| Skyfield and pyERFA, 44 random dates 1900 to 2050 | Sun and Moon directions | 1.9 milliarcseconds |

The 2024 points are all off in the same direction by about the same amount, which is what a
different model of the Moon's motion looks like, not what a bug in Umbra would look like. Against
the 2017 table, made from a JPL ephemeris like Umbra's, the difference is ten times smaller. Both
are smaller than the 1 to 3 km by which mountains and valleys on the Moon's edge move the real
limits, which neither NASA's tables nor Umbra model. Every comparison, tolerance and source is in
[docs/VALIDATION.md](docs/VALIDATION.md).

## Try it

```console
$ cargo install --git https://github.com/not0aag/umbra
$ export UMBRA_EPHEMERIS=path/to/de421.bsp
$ umbra list --from 2026-01-01 --to 2028-01-01
2026-02-17 12:11:50.6  annular  γ -0.9743  mag 0.9630  at  64°43.1′S  86°45.4′E  2m19.7s  635 km wide
2026-08-12 17:45:50.3  total    γ +0.8977  mag 1.0386  at  65°13.4′N  25°12.9′W  2m18.1s  293 km wide
2027-02-06 15:59:32.0  annular  γ -0.2952  mag 0.9281  at  31°18.2′S  48°27.2′W  7m50.9s  282 km wide
2027-08-02 10:06:34.1  total    γ +0.1421  mag 1.0790  at  25°30.2′N  33°11.8′E  6m22.4s  258 km wide
```

Umbra needs a JPL ephemeris file. DE421 (16 MB, 1900 to 2050) is the one it was built and tested
with; download `de421.bsp` from JPL's
[planetary ephemeris directory](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/). A 1 MB slice
covering 2017 to 2030 is in [`tests/data`](tests/data) and is enough for every example on this
page.

| Command | What it gives you |
|---|---|
| `umbra where <date> --lat … --lon …` | contact times and how much of the Sun is hidden at one place |
| `umbra list --from … --to …` | every eclipse in a date range |
| `umbra path <date> [--geojson out.json]` | NASA-style path table, and GeoJSON for QGIS or a web map |
| `umbra map <date> -o map.svg` | the maps on this page |
| `umbra elements <date>` | the eight shadow numbers as polynomials, with their measured fit error |
| `umbra trim --from … --to … -o small.bsp` | a cut-down ephemeris with only the Sun, Moon and Earth |

Every command takes `--json`, and `--delta-t <s>` to set the difference between atomic time and
the Earth's rotation. Without it Umbra uses the Espenak and Meeus model, which is a forecast for
future dates.

To rebuild the pictures on this page (the script needs matplotlib, numpy and Pillow):

```console
cargo run --release --example readme_data -- tests/data/de421-2017-2030.bsp readme-data
cargo test --release --test validation -- --nocapture --test-threads 1 > readme-data/validation.txt
python scripts/readme_images.py readme-data docs/img
```

## Engineering notes

There are 47 tests: unit tests in every module, the validation suite above, doc examples, and a
robustness suite that feeds 2,500 truncated and randomly corrupted copies of the ephemeris to the
parser and requires an error, never a crash. CI runs them on Linux, macOS and Windows and on the
minimum supported Rust version, 1.85. The crate forbids `unsafe` code and has five dependencies:
rayon, serde, serde_json, thiserror and clap.

On a 4 vCPU cloud machine, a release build finds all 32 eclipses of 2017 to 2030 in about 75 ms,
and a global map of 64,800 places takes 0.5 s spread over the cores.

## Limits

- The Moon is a smooth ball here, as in NASA's tables. Its mountains and valleys move the real
  limits by 1 to 3 km and contact times by 1 to 3 s.
- The difference between atomic time and the Earth's rotation is a forecast for future dates.
  Each second of error moves the whole path about 460 m east or west, so pass `--delta-t` when
  you have a better value.
- No atmospheric refraction, so near sunrise and sunset the moment the eclipsed Sun appears can
  be off by a few minutes.
- Dates are limited to what the ephemeris file covers: 1900 to 2050 for DE421.

## Repository map

| Path | What is in it |
|---|---|
| `src/spk.rs` | Reading NASA's binary ephemeris format |
| `src/ephemeris.rs` | Sun and Moon positions with light time and aberration |
| `src/frames.rs` | Precession, nutation and sidereal time |
| `src/besselian.rs` | The eight shadow numbers and their polynomial fit |
| `src/local.rs` | Contact times and how much of the Sun is hidden at one place |
| `src/path.rs` | Central line, limits, width, duration, greatest eclipse |
| `src/search.rs` | Finding every eclipse in a date range |
| `src/render.rs`, `src/geojson.rs` | SVG maps and GeoJSON |
| `src/geo.rs`, `src/roots.rs`, `src/time.rs` | The Earth's shape, root finding, time scales |
| `tests/` | Validation against NASA and the USNO, and the damaged-file suite |
| `examples/`, `scripts/` | The numbers and pictures on this page, and the Skyfield cross-check |
| `docs/` | Method, validation, architecture and decision records |

## Acknowledgements

Eclipse predictions used for validation are by Fred Espenak, NASA's GSFC, and by the
Astronomical Applications Department of the U.S. Naval Observatory. Planetary positions are from
JPL's DE421. Precession and nutation follow ERFA (BSD 3-clause; see
[THIRD_PARTY.md](THIRD_PARTY.md)). Land outlines are from Natural Earth (public domain).

## Licence

MIT or Apache 2.0, at your option.
