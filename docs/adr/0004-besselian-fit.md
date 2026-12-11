# 4. Fit degree-5 polynomials by QR and measure the residual

## Status

Accepted.

## Context

Besselian elements are conventionally published as cubic polynomials over a few hours. Umbra computes them itself, so it can choose the degree, the span and the method, and it must know how good the result is.

## Decision

Sample the instantaneous elements every 10 minutes over ±4 h of a whole TT hour, scale time to t/span, and fit degree 5 by Householder QR. Unwrap μ before fitting. After fitting, evaluate at the midpoints between samples against freshly computed elements and store the largest difference as `max_residual`.

## Consequences

- Residual about 3 × 10⁻⁹ Earth radii (2 cm) for 2024-04-08, far below the position errors that matter, over a longer span than published cubics cover.
- QR avoids the loss of precision of the normal equations, whose condition number squares.
- The fit and its check cost under a hundred ephemeris evaluations per eclipse, which is negligible.
- `search` refits around the whole hour nearest greatest eclipse, as NASA does, so the printed elements are directly comparable with published ones.
