//! Writes the numbers behind the README's pictures for the eclipse of 8 April 2024.
//!
//! ```text
//! cargo run --release --example readme_data -- tests/data/de421-2017-2030.bsp readme-data
//! python scripts/readme_images.py readme-data docs/img
//! ```
//!
//! Four CSV files, all computed by the library and nothing else:
//!
//! - `elements.csv`: the Besselian elements every 4 minutes over eight hours, enough to draw
//!   the Earth as the Sun sees it with the Moon's shadow on it at each moment.
//! - `path.csv`: the path table at one minute steps (central line and both limits).
//! - `montreal.csv`: where Montreal sits relative to the shadow, every 30 seconds through the
//!   partial phases and every 2 seconds around totality.
//! - `montreal_events.csv`: Montreal's contact times.

use std::fmt::Write as _;
use std::path::PathBuf;

use umbra::besselian::FitOptions;
use umbra::ephemeris::Ephemeris;
use umbra::geo::Observer;
use umbra::local::{circumstances, project};
use umbra::path::path;
use umbra::search::eclipse_near;
use umbra::spk::Spk;
use umbra::time::{DeltaT, Ut};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let ephemeris = args.next().ok_or("usage: readme_data <de.bsp> <out_dir>")?;
    let out = PathBuf::from(args.next().unwrap_or_else(|| "readme-data".into()));
    std::fs::create_dir_all(&out)?;
    let eph = Ephemeris::new(Spk::open(ephemeris)?)?;
    let found = eclipse_near(&eph, Ut::parse("2024-04-08")?, DeltaT::Model, FitOptions::default())?;
    let b = &found.besselian;

    let mut csv = String::from("t_hours,ut,x,y,d,mu,l1,l2,tan_f1,tan_f2\n");
    for k in -60..=60 {
        let t = f64::from(k) / 15.0;
        let e = b.at(t);
        writeln!(
            csv,
            "{t:.4},{},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
            b.ut(t),
            e.x,
            e.y,
            e.d,
            e.mu,
            e.l1,
            e.l2,
            e.tan_f1,
            e.tan_f2
        )?;
    }
    std::fs::write(out.join("elements.csv"), csv)?;

    let mut csv = String::from(
        "t_hours,ut,central_lat,central_lon,north_lat,north_lon,south_lat,south_lon,width_km,duration_s\n",
    );
    let blank = |v: Option<f64>| v.map_or(String::new(), |v| format!("{v:.4}"));
    for row in path(b, 1.0)? {
        writeln!(
            csv,
            "{:.5},{},{:.4},{:.4},{},{},{},{},{},{}",
            row.t,
            row.ut,
            row.central.lat,
            row.central.lon,
            blank(row.north.map(|p| p.lat)),
            blank(row.north.map(|p| p.lon)),
            blank(row.south.map(|p| p.lat)),
            blank(row.south.map(|p| p.lon)),
            blank(row.width_km),
            blank(row.duration_s)
        )?;
    }
    std::fs::write(out.join("path.csv"), csv)?;

    let montreal = Observer::new(45.50, -73.57, 0.0)?;
    let c = circumstances(b, &montreal)?.ok_or("Montreal sees no eclipse")?;
    let hours = |ut: Ut| b.hours_from_ut(ut);
    let (c1, c4) = (c.c1.ok_or("no first contact")?.ut, c.c4.ok_or("no last contact")?.ut);
    let (c2, c3) = (c.c2.ok_or("no totality")?.ut, c.c3.ok_or("no totality")?.ut);
    let mut events = String::from("event,t_hours,ut\n");
    for (name, ut) in [("C1", c1), ("C2", c2), ("max", c.max.ut), ("C3", c3), ("C4", c4)] {
        writeln!(events, "{name},{:.6},{ut}", hours(ut))?;
    }
    std::fs::write(out.join("montreal_events.csv"), events)?;

    let mut times = Vec::new();
    let (a, z) = (hours(c1) - 5.0 / 60.0, hours(c4) + 5.0 / 60.0);
    let mut t = a;
    while t <= z {
        times.push(t);
        t += 30.0 / 3600.0;
    }
    let (fine_a, fine_z) = (hours(c2) - 120.0 / 3600.0, hours(c3) + 120.0 / 3600.0);
    let mut t = fine_a;
    while t <= fine_z {
        times.push(t);
        t += 2.0 / 3600.0;
    }
    times.sort_by(f64::total_cmp);
    let mut csv = String::from("t_hours,ut,u,v,l1,l2,sin_alt\n");
    for t in times {
        let p = project(&b.at(t), &montreal);
        writeln!(
            csv,
            "{t:.6},{},{:.9},{:.9},{:.9},{:.9},{:.6}",
            b.ut(t),
            p.u,
            p.v,
            p.l1,
            p.l2,
            p.sin_alt
        )?;
    }
    std::fs::write(out.join("montreal.csv"), csv)?;
    println!("wrote {}", out.display());
    Ok(())
}
