# Third-party material

Umbra's own code is MIT OR Apache-2.0. It contains or relies on the following material from others.

## ERFA (precession, nutation, sidereal time)

`src/frames.rs` is an independent Rust implementation of IAU 2006 precession, IAU 2000B nutation and the related sidereal-time expressions. Its series coefficients and its test values (copied digit for digit from `t_erfa_c.c`) come from ERFA, which is distributed under the license below. As ERFA asks, note that this is derived from ERFA, a library derived from SOFA, and not from SOFA itself.

```text
Copyright (C) 2013-2021, NumFOCUS Foundation.
All rights reserved.

This library is derived, with permission, from the International
Astronomical Union's "Standards of Fundamental Astronomy" library,
available from http://www.iausofa.org.

The ERFA version is intended to retain identical
functionality to the SOFA library, but made distinct through
different function and file names, as set out in the SOFA license
conditions. The SOFA original has a role as a reference standard
for the IAU and IERS, and consequently redistribution is permitted only
in its unaltered state. The ERFA version is not subject to this
restriction and therefore can be included in distributions which do not
support the concept of "read only" software.

Although the intent is to replicate the SOFA API (other than replacement of
prefix names) and results (with the exception of bugs; any that are
discovered will be fixed), SOFA is not responsible for any errors found
in this version of the library.

If you wish to acknowledge the SOFA heritage, please acknowledge that
you are using a library derived from SOFA, rather than SOFA itself.


TERMS AND CONDITIONS

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1 Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

2 Redistributions in binary form must reproduce the above copyright
   notice, this list of conditions and the following disclaimer in the
   documentation and/or other materials provided with the distribution.

3 Neither the name of the Standards Of Fundamental Astronomy Board, the
   International Astronomical Union nor the names of its contributors
   may be used to endorse or promote products derived from this software
   without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## JPL DE421 (test fixture)

`tests/data/de421-2017-2030.bsp` is a slice of the JPL DE421 planetary ephemeris (W. M. Folkner, J. G. Williams and D. H. Boggs, "The Planetary and Lunar Ephemeris DE 421", IPN Progress Report 42-178, 2009), cut with `umbra trim`. It is published by NASA's Jet Propulsion Laboratory as a free download; see [tests/data/README.md](tests/data/README.md) for provenance.

## Natural Earth (land outlines)

`assets/ne_110m_land.txt` is converted from Natural Earth's 1:110m land polygons, which are in the public domain. Made with Natural Earth.

## Validation data

The expected values in `tests/validation.rs` are quoted from:

- NASA eclipse predictions by Fred Espenak, NASA's GSFC (eclipse.gsfc.nasa.gov): the 2017 and 2024 path tables and the 2021–2030 decade catalogue.
- U.S. Naval Observatory, Astronomical Applications Department, solar eclipse local-circumstances API. A work of the U.S. Government.

These are used as reference numbers only; no NASA or USNO code is included, and neither organisation endorses this project.
