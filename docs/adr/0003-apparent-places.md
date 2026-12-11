# 3. Use apparent places for the shadow axis

## Status

Accepted; supersedes an earlier choice of geometric positions.

## Context

The shadow axis can be built from light-time corrected barycentric ("geometric") positions of the Sun and Moon, or from classical apparent places, which add annual aberration to both. The two put the shadow about 0.6 km apart on the ground.

Umbra first defaulted to geometric positions, on the argument that the shadow is geometry and aberration is about observers. Writing the methodology exposed the flaw: a single barycentric axis is exact only for rays reaching the Earth's centre. Rays reaching the surface passed the Moon up to 21 ms later, when the Moon was v·ζ/c ≈ 0.6 km further along the Earth's orbit. In the Earth's frame, apparent places describe the grazing rays correctly at every height.

## Decision

Default to apparent places (`Convention::Apparent`). Keep `Convention::Geometric` and `--geometric` so the comparison can be reproduced.

## Consequences

- Against NASA's 2017 path table, computed from JPL DE405, the worst point improved from 0.60 km to 0.13 km.
- Against the 2024 table, computed from the analytic VSOP87/ELP2000-85 theories, the worst point grew from 0.64 km to 1.17 km. The difference is a uniform east–west offset, consistent with the different lunar theory, so the 2024 tolerance was set from the 2017 result plus that offset rather than tuned to the earlier, accidental agreement.
- The test that the two conventions differ by 0.3–1 km stays, now as a check on the size of the effect.
