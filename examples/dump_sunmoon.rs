//! Prints geocentric Sun/Moon RA, Dec, distance (true equator of date) for
//! cross-checking against an independent implementation (scripts/crosscheck.py).
use umbra::{ephemeris::Ephemeris, spk::Spk, time::Tt};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: dump_sunmoon <de.bsp> <tt_jd>...")?;
    let eph = Ephemeris::new(Spk::open(path)?)?;
    for jd in std::env::args().skip(2) {
        let tt = Tt(jd.parse()?);
        let sm = eph.sun_moon(tt, tt.to_ut(69.0))?;
        for (name, v) in [("sun", sm.sun), ("moon", sm.moon)] {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let ra = v[1].atan2(v[0]).to_degrees().rem_euclid(360.0);
            let dec = (v[2] / r).asin().to_degrees();
            println!("{jd} {name} {ra:.9} {dec:.9} {r:.4}");
        }
        println!("{jd} gast {:.12}", sm.orientation.gast.to_degrees());
    }
    Ok(())
}
