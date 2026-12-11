"""Independent cross-check of Umbra's Sun/Moon positions and sidereal time.

Uses Skyfield (astrometric = light-time corrected, no aberration, rotated to
the true equator and equinox of date) and pyERFA's gst06a. Run:
    python3 scripts/crosscheck.py de421.bsp path/to/dump_output.txt
where the dump comes from `cargo run --example dump_sunmoon`.
"""
import math, sys
import erfa
from skyfield.api import load
from skyfield import framelib

def main(bsp, dump):
    eph = load(bsp)
    earth, sun, moon = eph["earth"], eph["sun"], eph["moon"]
    ts = load.timescale(builtin=True)
    worst = {"sun": 0.0, "moon": 0.0, "dist": 0.0, "gast": 0.0}
    for line in open(dump):
        jd, name, *vals = line.split()
        jd = float(jd)
        t = ts.tt_jd(jd)
        if name == "gast":
            ut1 = jd - 69.0 / 86400.0
            g = math.degrees(erfa.gst06a(ut1, 0.0, jd, 0.0))
            worst["gast"] = max(worst["gast"], abs(g - float(vals[0])) * 3600)
            continue
        ra, dec, r = map(float, vals)
        body = sun if name == "sun" else moon
        x, y, z = earth.at(t).observe(body).frame_xyz(framelib.true_equator_and_equinox_of_date).km
        rr = math.sqrt(x * x + y * y + z * z)
        ra2 = math.degrees(math.atan2(y, x)) % 360
        dec2 = math.degrees(math.asin(z / rr))
        sep = math.hypot((ra - ra2) * math.cos(math.radians(dec)), dec - dec2) * 3600
        worst[name] = max(worst[name], sep)
        worst["dist"] = max(worst["dist"], abs(rr - r))
    print(f"max angular difference: sun {worst['sun']*1000:.3f} mas, moon {worst['moon']*1000:.3f} mas")
    print(f"max distance difference: {worst['dist']*1000:.1f} m")
    print(f"max GAST difference vs erfa.gst06a: {worst['gast']*1000:.3f} mas")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
