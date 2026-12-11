# Test data

## `de421-2017-2030.bsp`

A slice of JPL's DE421 planetary ephemeris holding only what Umbra reads (Sun, Earth–Moon barycentre, Earth, Moon, solar-system barycentre) for 2017-01-01 to 2031-01-01. It keeps the test suite self-contained at 1 MB instead of 16 MB.

| | |
|---|---|
| Source file | `de421.bsp`, 16,788,480 bytes, sha256 `a20a7139da04cbc462454634918e9a9ca69127044e2cc9d4f9c16e238d2deedc` |
| Source origin | JPL's DE421 as distributed at https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/ (copy retrieved from the Skyfield project's test data, since JPL's server was not reachable from the build machine) |
| Command | `umbra trim --from 2017-01-01 --to 2031-01-01 -o de421-2017-2030.bsp` |
| Result | 1,038,336 bytes, sha256 `41ba6a549712df4ad3a6e51a9719bb154ee6ea7c8b1c8b9730946ae4cac05a0c` |
| Check | `umbra list --json` from February 2017 to December 2030 is byte-for-byte identical with the full file and with this slice |

To check the source file yourself, compare its sha256 with a fresh download from JPL.

## Reference values in `tests/validation.rs`

All retrieved on 2026-12-11.

| Source | What | Where |
|---|---|---|
| NASA GSFC, F. Espenak | Path tables for 2017-08-21 and 2024-04-08 | eclipse.gsfc.nasa.gov `/SEpath/SEpath2001/SE2017Aug21Tpath.html`, `SE2024Apr08Tpath.html` |
| NASA GSFC, F. Espenak | Decade catalogue 2021–2030 | eclipse.gsfc.nasa.gov `/SEdecade/SEdecade2021.html` |
| U.S. Naval Observatory | Local circumstances for six places | aa.usno.navy.mil solar eclipse API (`/api/eclipses/solar/date`) |

The USNO values were read through a web-fetching tool that summarises pages, because the API was not reachable from the build machine's shell. Each number was checked for internal consistency (contact order, durations matching C3 − C2), but a re-fetch of the raw JSON would make the provenance airtight; see [docs/VALIDATION.md](../../docs/VALIDATION.md).
