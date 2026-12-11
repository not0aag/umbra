# Methodology

How Umbra turns an ephemeris file into eclipse circumstances, and the choices that matter at the kilometre and second level. References are listed at the end. The classical treatment followed here is chapter 11 of the *Explanatory Supplement to the Astronomical Almanac* (3rd ed., Urban & Seidelmann 2013).

## Time

Umbra works in Terrestrial Time (TT) for the ephemeris and Universal Time (UT1) for the Earth's rotation, linked by ΔT = TT − UT1.

- ΔT comes from the Espenak–Meeus polynomials (the ones used for NASA's *Five Millennium Canon*) unless `--delta-t` fixes it. For past eclipses this is within a few tenths of a second of the measured value; for future ones it is a forecast. One second of ΔT error shifts the whole ground track by about 0.46 km in longitude at the equator, and contact times by up to a second.
- TDB is taken as TT. They differ by under 2 ms.
- UTC is taken as UT1. They differ by under 0.9 s by definition, and only the rotation of the Earth sees it.

## Positions

`ephemeris::Ephemeris::sun_moon_apparent` returns the geocentric vectors to the Sun and Moon that define the shadow:

1. The SPK segments give barycentric positions of the Sun, the Earth–Moon barycentre (EMB), and the Earth and Moon relative to the EMB. `spk` evaluates each type-2 Chebyshev record with Clenshaw's recurrence.
2. Light time: each body is taken where it was when the light now arriving at the geocentre left it, τ = |r| / c earlier. Three fixed-point iterations converge far below a millimetre.
3. Annual aberration from the Earth's barycentric velocity is applied to both directions, distances kept. These are the classical *apparent places* (see below).
4. The vectors are rotated from the ICRS into the true equator and equinox of date with IAU 2006 precession (Fukushima–Williams angles) and IAU 2000B nutation. Greenwich apparent sidereal time is the IAU 2006 mean sidereal time plus the equation of the equinoxes Δψ cos ε, leaving out the complementary terms (under 3 mas). These routines are independent Rust code following ERFA's algorithms, and the unit tests use ERFA's own test values.

`scripts/crosscheck.py` compares the light-time-corrected positions (before aberration, which Skyfield calls *astrometric*) with Skyfield in its true-of-date frame, and the sidereal time with pyERFA's `gst06a`. On 44 random dates between 1900 and 2050 the largest differences were 1.4 mas for the Sun, 1.9 mas for the Moon, 0.9 m in distance and 3.4 mas in sidereal time (the last from the omitted complementary terms and from 2000B against the full 2000A nutation). One milliarcsecond of the Moon's direction is under 2 m on the ground.

### Why aberration belongs in the shadow

It is tempting to think the shadow is a purely geometric object, so aberration, which describes how a moving observer *sees* light, should be left out. An early version of Umbra did exactly that. It is wrong by about 0.6 km at the Earth's surface, and seeing why is a nice exercise in reference frames.

Work in the barycentric frame. The ray that grazes the Moon's limb and reaches a point P at time t passed the Moon a light time earlier. For the Earth's centre that is τ ≈ 1.3 s. For a point on the surface facing the Moon, a distance ζ closer to it, the ray passed the Moon ζ/c later, up to 21 ms. In those 21 ms the Moon moved v·ζ/c along the Earth's orbit, where v ≈ 30 km/s, so the rays reaching the surface come from a Moon about 0.6 km further along than the rays reaching the centre. A single straight shadow axis built from barycentric positions at one light time is therefore exact at the geocentre and 0.6 km off at the surface.

Now work in the Earth's frame, which moves at v. There, light from the Sun travels along the aberrated direction n − v/c, and the Moon's position a light time ago is its geocentric position, which moves at only 1 km/s. A shadow axis through the Moon's geocentric position, pointing along the aberrated Sun direction, is the path every grazing ray follows near the Earth, to about 20 m. Applying the same first-order aberration to the Moon's barycentric light-time position gives exactly that geocentric position. So the classical convention, apparent places for both bodies, is the right one at every height. Writing the line out in either frame gives the same thing: the barycentric line plus a shift v·ζ/c that grows with distance from the fundamental plane.

The test suite confirms it. The 2017 NASA path table was computed from JPL DE405, close to the DE421 that Umbra reads. With apparent places Umbra agrees with every point of that table to within 0.13 km. Without aberration the worst point is 0.60 km off, the size the argument predicts. In Besselian terms the two conventions have nearly the same x and y and differ by about 19″ in the axis direction μ, which the projection onto a surface one Earth radius away turns into 0.56–0.62 km.

`Convention::Geometric` (`--geometric`) is kept so the difference can be reproduced, and the test `apparent_and_geometric_conventions_agree_within_a_kilometre` checks that the gap stays between 0.3 and 1 km.

## Besselian elements

In the *fundamental plane* (through the Earth's centre, perpendicular to the Moon–Sun shadow axis) an eclipse is described by eight slowly varying functions of time:

| Element | Meaning |
|---|---|
| x, y | the shadow axis's coordinates in the plane, in Earth equatorial radii |
| d, μ | declination and Greenwich hour angle of the axis direction |
| l1, l2 | radii of the penumbral and umbral cones in the plane (l2 < 0 for a total eclipse) |
| tan f1, tan f2 | half-angles of the two cones |

`besselian::instantaneous` computes them at an instant from the Sun and Moon vectors. `Besselian::fit` samples them every 10 minutes across ±4 hours of a reference whole hour t0 (TT) and fits each one with a degree-5 polynomial in t / span, solved by Householder QR (normal equations lose about half the digits). μ is unwrapped before fitting so it is continuous.

The fit is checked, not assumed: `max_residual` evaluates the fitted polynomials at the midpoints between samples and compares them with fresh instantaneous values. For the eclipses in the test suite the largest residual is about 3 × 10⁻⁹ Earth radii, or 2 cm. `umbra elements` prints it.

### Which radius of the Moon

The Moon's radius enters as k, in Earth radii. Two values are conventional:

- k = 0.2725076, the IAU mean radius, for the penumbra (first and last contact), which is set by the Moon's outermost peaks.
- k = 0.272281, a smaller value, for the umbra (second and third contact, path limits and durations), which better matches the valleys through which the last sunlight shines (Baily's beads).

Umbra uses these by default, as NASA does, and `FitOptions` or `--k-umbra` change them. USNO's durations fall between the values Umbra gets with the two k values, which suggests USNO uses a single radius between them.

## Local circumstances

For an observer at geodetic latitude φ, longitude λ and height h, `local::project` computes the observer's coordinates (ξ, η, ζ) in the fundamental plane from ρ sin φ′ and ρ cos φ′ on the WGS 84 ellipsoid and the hour angle μ + λ. The shadow cone radii at the observer are L1 = l1 − ζ tan f1 and L2 = l2 − ζ tan f2, and the distance from the axis is Δ = √((x − ξ)² + (y − η)²).

- Contacts: first and last contact are where Δ = L1, second and third where Δ = |L2|. Umbra scans for sign changes at one-minute steps across the elements' validity span and refines each root with Brent's method to 10⁻⁹ h (4 µs). The scan uses one-minute steps, so two contacts closer than a minute could be missed; only a grazing eclipse at the very edge of the umbra would produce that.
- Maximum is the minimum of Δ, found with Brent's minimiser.
- Magnitude at maximum is (L1 − Δ) / (L1 + L2), the fraction of the Sun's diameter covered.
- Obscuration (fraction of the Sun's area covered) comes from the area of the lens formed by two overlapping discs with radius ratio (L1 − L2) / (L1 + L2).
- Contacts with the Sun below the horizon are still reported, flagged by their negative altitude, as USNO's API does. `visible_magnitude` gives the best magnitude actually seen, using sunrise or sunset when maximum happens below the horizon.

## The path

### Central line

The central line is where the shadow axis meets the ellipsoid. Umbra stretches the fundamental plane by 1/√(1 − e²) along the Earth's axis so the ellipsoid becomes a sphere, intersects the axis with it, and converts back. `path::central_span` finds the times where the axis first and last touches the Earth by root-finding on x² + y₁² = 1.

### Limits

A point on the northern or southern limit is where the edge of the umbra grazes the ground: at that instant the observer is on the cone's edge (Δ = |L2|) and that edge is moving along itself relative to the observer, so the observer sees the eclipse just reach total and then recede.

Umbra parametrises the edge of the umbra by its position angle Q around the axis. For each Q the edge point projects to a place on the ellipsoid, and the condition above becomes d/dt (Δ − |L2|) = 0 at that place. That is a one-dimensional root in Q, which Brent's method solves. Of the two roots, the northern limit is the one on the left of the shadow's velocity (positive cross product with the direction of motion).

### Width

A path's width is not the distance between the two limit points computed for the same instant: the shadow moves obliquely, so those points are offset along the track. The first version of Umbra measured that distance and got 218 km where NASA prints 190 km. Umbra instead measures the *perpendicular width*: the north–south chord's component perpendicular to the central line's direction of travel, in local east–north–up kilometres. That agrees with NASA's tables to within 0.5 km.

### Greatest eclipse and type

*Greatest eclipse* is the instant of minimum x² + y², the axis's closest approach to the Earth's centre. γ is that minimum distance with the sign of y. For a partial eclipse, the magnitude is computed at the point of the Earth's limb nearest the axis, found in the stretched (spherical) frame.

The type follows the sign of L2 along the central line: negative everywhere for total, positive everywhere for annular, a sign change for hybrid. Partial eclipses have no central line.

## Searching for eclipses

`search::eclipses_between` steps through time at half-day intervals looking for sign changes of the instantaneous x where l1 > 0.3 (near new Moon). Brent's method refines each one, and an eclipse exists if |y| < 1 + l1 + 0.05 there. The elements are then refitted around the whole TT hour nearest greatest eclipse, as NASA does, and the eclipse is kept if γ < 1 + l1.

## References

- S. E. Urban and P. K. Seidelmann (eds.), *Explanatory Supplement to the Astronomical Almanac*, 3rd ed., University Science Books, 2013. Chapter 11, "Eclipses of the Sun and Moon".
- J. Meeus, *Elements of Solar Eclipses 1951–2200*, Willmann-Bell, 1989.
- F. Espenak and J. Meeus, *Five Millennium Canon of Solar Eclipses: −1999 to +3000*, NASA/TP-2006-214141, 2006. Source of the ΔT polynomials.
- W. M. Folkner, J. G. Williams and D. H. Boggs, "The Planetary and Lunar Ephemeris DE 421", IPN Progress Report 42-178, 2009.
- IAU SOFA Board, *IAU SOFA Software Collection*; ERFA (Essential Routines for Fundamental Astronomy), the BSD-licensed derivative.
- R. P. Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973.
- T. Vincenty, "Direct and inverse solutions of geodesics on the ellipsoid with application of nested equations", *Survey Review* 23 (176), 1975.
