# 2. Port the IAU frame models from ERFA

## Status

Accepted.

## Context

Sun and Moon vectors from DE421 are in the ICRS. The shadow geometry needs them in the true equator and equinox of date, and the Earth's rotation needs Greenwich apparent sidereal time. The reference implementations are SOFA and its BSD-licensed derivative ERFA.

## Decision

Implement IAU 2006 precession (Fukushima–Williams angles), IAU 2000B nutation (77 luni-solar terms plus fixed planetary offsets) and IAU 2006 sidereal time in Rust, following ERFA's routines. Test against the values in ERFA's own test program. Leave out the full 2000A nutation and the equation-of-the-equinoxes complementary terms.

## Consequences

- 2000B is within about 1 mas of 2000A, and the omitted terms are under 3 mas; together under 6 m on the ground at the Moon's distance, far below every other error.
- ERFA's license (BSD 3-clause) is reproduced in THIRD_PARTY.md, as it requires.
- Adding 2000A later is a contained change to one function.
