# 5. Solve limits as a 1-D root and measure width perpendicular to the track

## Status

Accepted.

## Context

A northern or southern limit point is where the umbra's edge grazes the ground: the observer is on the edge and the edge is moving along itself. Found naively, that is a two-dimensional search in latitude and longitude at each time. Separately, the first implementation took the path width as the distance between the two limit points at the same instant and got 218 km where NASA's table says 190 km.

## Decision

Parametrise the umbra's edge by position angle Q, project each edge point to the ellipsoid, and solve d/dt(Δ − |L2|) = 0 in Q with Brent's method. Pick north and south by the sign of the cross product with the shadow's velocity. Measure width as the component of the north–south chord perpendicular to the central line's direction of travel, in local east–north–up kilometres.

## Consequences

- Limits agree with NASA's DE405-based table to 0.13 km and widths with both tables to 0.5 km.
- Near the ends of the path, where the edge leaves the Earth, a limit may not exist; the functions return `None` there rather than a bad point.
