//! `umbra`: solar eclipse circumstances from a JPL ephemeris.

use clap::{Args, Parser, Subcommand};
use std::path::PathBuf;
use std::process::ExitCode;
use umbra::besselian::{Convention, FitOptions, K_UMBRA};
use umbra::ephemeris::Ephemeris;
use umbra::geo::Observer;
use umbra::local::{Circumstances, Event, LocalKind, circumstances};
use umbra::path::{EclipseKind, Greatest, LatLon, path};
use umbra::search::{Found, eclipse_near, eclipses_between};
use umbra::spk::Spk;
use umbra::time::{DeltaT, Ut};
use umbra::{Error, geojson, render};

/// Like `println!`, but a closed pipe (`umbra list | head`) ends the program quietly instead of
/// panicking, as other command line tools do.
macro_rules! out {
    ($($arg:tt)*) => {{
        use std::io::Write as _;
        if let Err(e) = writeln!(std::io::stdout().lock(), $($arg)*) {
            if e.kind() == std::io::ErrorKind::BrokenPipe {
                std::process::exit(0);
            }
            eprintln!("umbra: cannot write output: {e}");
            std::process::exit(1);
        }
    }};
}

/// Solar eclipse paths and local circumstances, computed from a JPL DE
/// planetary ephemeris.
#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Cli {
    #[command(flatten)]
    common: Common,
    #[command(subcommand)]
    command: Command,
}

#[derive(Args)]
struct Common {
    /// JPL SPK ephemeris file (e.g. de421.bsp). Defaults to $UMBRA_EPHEMERIS,
    /// then ./de421.bsp.
    #[arg(long, global = true, value_name = "FILE")]
    ephemeris: Option<PathBuf>,
    /// Use a fixed ΔT = TT − UT1 in seconds instead of the Espenak–Meeus model.
    #[arg(long, global = true, value_name = "SECONDS", allow_negative_numbers = true)]
    delta_t: Option<f64>,
    /// Lunar radius for total/annular contacts, in Earth radii.
    #[arg(long, global = true, default_value_t = K_UMBRA)]
    k_umbra: f64,
    /// Use geometric positions without aberration (about 0.6 km off at the
    /// surface; for comparison with the default apparent places).
    #[arg(long, global = true)]
    geometric: bool,
    /// Print JSON instead of text.
    #[arg(long, global = true)]
    json: bool,
}

#[derive(Subcommand)]
enum Command {
    /// List solar eclipses between two dates.
    List {
        /// First date, YYYY-MM-DD.
        #[arg(long)]
        from: String,
        /// Last date, YYYY-MM-DD.
        #[arg(long)]
        to: String,
    },
    /// Contact times, magnitude and obscuration for one place.
    Where {
        /// A date within two days of the eclipse, YYYY-MM-DD.
        date: String,
        /// Latitude, degrees north.
        #[arg(long, allow_negative_numbers = true)]
        lat: f64,
        /// Longitude, degrees east (west is negative).
        #[arg(long, allow_negative_numbers = true)]
        lon: f64,
        /// Height above the ellipsoid, metres.
        #[arg(long, default_value_t = 0.0, allow_negative_numbers = true)]
        height: f64,
    },
    /// Table of the central line and limits, like NASA's path tables.
    Path {
        /// A date within two days of the eclipse, YYYY-MM-DD.
        date: String,
        /// Minutes between rows.
        #[arg(long, default_value_t = 10.0)]
        step: f64,
        /// Also write the path as GeoJSON to this file.
        #[arg(long, value_name = "FILE")]
        geojson: Option<PathBuf>,
    },
    /// Draw an SVG map of the eclipse.
    Map {
        /// A date within two days of the eclipse, YYYY-MM-DD.
        date: String,
        /// Output SVG file.
        #[arg(short, long, value_name = "FILE")]
        output: PathBuf,
        /// Grid spacing for the magnitude contours, degrees.
        #[arg(long, default_value_t = 1.0)]
        grid: f64,
        /// Image width in pixels.
        #[arg(long, default_value_t = 1200.0)]
        width: f64,
    },
    /// Print the Besselian elements as polynomials.
    Elements {
        /// A date within two days of the eclipse, YYYY-MM-DD.
        date: String,
    },
    /// Write a smaller ephemeris with only the Sun, Moon and Earth between
    /// two dates.
    Trim {
        /// First date, YYYY-MM-DD.
        #[arg(long)]
        from: String,
        /// Last date, YYYY-MM-DD.
        #[arg(long)]
        to: String,
        /// Output file.
        #[arg(short, long, value_name = "FILE")]
        output: PathBuf,
    },
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(&cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("umbra: {e}");
            ExitCode::FAILURE
        }
    }
}

fn open_spk(common: &Common) -> Result<Spk, Error> {
    let path = common
        .ephemeris
        .clone()
        .or_else(|| std::env::var_os("UMBRA_EPHEMERIS").map(PathBuf::from))
        .unwrap_or_else(|| PathBuf::from("de421.bsp"));
    Spk::open(&path).map_err(|e| {
        Error::Io(format!(
            "{e}\n  Umbra needs a JPL ephemeris. Download de421.bsp (16 MB) from \
             https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/ and pass --ephemeris, \
             or set UMBRA_EPHEMERIS. (Tried {}.)",
            path.display()
        ))
    })
}

fn delta_t(common: &Common) -> DeltaT {
    common.delta_t.map_or(DeltaT::Model, DeltaT::Fixed)
}

fn options(common: &Common) -> FitOptions {
    FitOptions {
        k_umbra: common.k_umbra,
        convention: if common.geometric {
            Convention::Geometric
        } else {
            Convention::Apparent
        },
        ..FitOptions::default()
    }
}

fn find(common: &Common, eph: &Ephemeris, date: &str) -> Result<Found, Error> {
    let day = Ut::parse(date)?;
    eclipse_near(eph, Ut(day.0 + 0.5), delta_t(common), options(common))
}

fn print_json(v: &impl serde::Serialize) -> Result<(), Error> {
    let s = serde_json::to_string_pretty(v).map_err(|e| Error::Io(e.to_string()))?;
    out!("{s}");
    Ok(())
}

fn write_file(path: &PathBuf, contents: &[u8]) -> Result<(), Error> {
    std::fs::write(path, contents).map_err(|e| Error::Io(format!("{}: {e}", path.display())))
}

fn kind_word(k: EclipseKind) -> &'static str {
    match k {
        EclipseKind::Partial => "partial",
        EclipseKind::Total => "total",
        EclipseKind::Annular => "annular",
        EclipseKind::Hybrid => "hybrid",
    }
}

/// Degrees and decimal minutes, NASA style: `25°17.2′N`.
fn dm(v: f64, pos: char, neg: char) -> String {
    let h = if v < 0.0 { neg } else { pos };
    let tenths = (v.abs() * 600.0).round() as i64;
    format!("{:>3}°{:02}.{}′{h}", tenths / 600, tenths % 600 / 10, tenths % 10)
}

fn place(p: LatLon) -> String {
    format!("{} {}", dm(p.lat, 'N', 'S'), dm(p.lon, 'E', 'W'))
}

fn duration(s: f64) -> String {
    let tenths = (s * 10.0).round() as i64;
    format!("{}m{:02}.{}s", tenths / 600, tenths % 600 / 10, tenths % 10)
}

fn clock(u: Ut) -> String {
    u.to_string()[11..].to_string()
}

fn summary(g: &Greatest) -> String {
    let mut line = format!(
        "{}  {:<8} γ {:+.4}  mag {:.4}",
        g.ut,
        kind_word(g.kind),
        g.gamma,
        g.magnitude
    );
    if let Some(p) = g.place {
        line.push_str(&format!("  at {}", place(p)));
    }
    if let Some(d) = g.duration_s {
        line.push_str(&format!("  {}", duration(d)));
    }
    if let Some(w) = g.width_km {
        line.push_str(&format!("  {w:.0} km wide"));
    }
    line
}

fn run(cli: &Cli) -> Result<(), Error> {
    let c = &cli.common;
    if let Command::Trim { from, to, output } = &cli.command {
        let spk = open_spk(c)?;
        let a = Ut::parse(from)?.to_tt(69.0).seconds_since_j2000() - 86_400.0;
        let b = Ut::parse(to)?.to_tt(69.0).seconds_since_j2000() + 86_400.0;
        let bytes = spk.trimmed(&[(10, 0), (3, 0), (301, 3), (399, 3)], a, b)?;
        write_file(output, &bytes)?;
        eprintln!("wrote {} ({} bytes)", output.display(), bytes.len());
        return Ok(());
    }
    let eph = Ephemeris::new(open_spk(c)?)?;
    match &cli.command {
        Command::List { from, to } => {
            let found = eclipses_between(&eph, Ut::parse(from)?, Ut::parse(to)?, delta_t(c))?;
            if c.json {
                return print_json(&found.iter().map(|f| &f.greatest).collect::<Vec<_>>());
            }
            for f in &found {
                out!("{}", summary(&f.greatest));
            }
        }
        Command::Elements { date } => {
            let f = find(c, &eph, date)?;
            let b = &f.besselian;
            if c.json {
                return print_json(b);
            }
            out!(
                "Besselian elements, t in hours from {} TT (ΔT = {:.1} s)",
                Ut(b.t0.0),
                b.delta_t
            );
            out!(
                "valid for |t| ≤ {} h; largest fit error {:.1e} Earth radii",
                b.span_hours,
                b.max_residual
            );
            let show = |name: &str, p: &umbra::besselian::Poly, deg: bool| {
                let k = if deg { 180.0 / std::f64::consts::PI } else { 1.0 };
                let terms: Vec<String> = p.0.iter().take(4).map(|v| format!("{:>+15.8}", v * k)).collect();
                out!("{name:<8}{}", terms.join(""));
            };
            out!("{:<8}{:>15}{:>15}{:>15}{:>15}", "", "t^0", "t^1", "t^2", "t^3");
            show("x", &b.x, false);
            show("y", &b.y, false);
            show("d (°)", &b.d, true);
            show("μ (°)", &b.mu, true);
            show("l1", &b.l1, false);
            show("l2", &b.l2, false);
            show("tan f1", &b.tan_f1, false);
            show("tan f2", &b.tan_f2, false);
            out!("(degree-{} fit; all terms are in --json)", umbra::besselian::DEGREE);
        }
        Command::Where { date, lat, lon, height } => {
            let f = find(c, &eph, date)?;
            let obs = Observer::new(*lat, *lon, *height)?;
            let local = circumstances(&f.besselian, &obs)?;
            if c.json {
                return print_json(&local);
            }
            out!("{}", summary(&f.greatest));
            match local {
                None => out!(
                    "Not eclipsed at {}.",
                    place(LatLon {
                        lat: obs.lat_deg,
                        lon: obs.lon_deg
                    })
                ),
                Some(l) => print_local(&l),
            }
        }
        Command::Path {
            date,
            step,
            geojson: out,
        } => {
            let f = find(c, &eph, date)?;
            let rows = path(&f.besselian, *step)?;
            if let Some(file) = out {
                let title = format!(
                    "{} solar eclipse of {}",
                    kind_word(f.greatest.kind),
                    &f.greatest.ut.to_string()[..10]
                );
                let v = geojson::path_collection(&title, &f.greatest, &rows);
                write_file(file, v.to_string().as_bytes())?;
            }
            if c.json {
                return print_json(&rows);
            }
            out!("{}", summary(&f.greatest));
            if rows.is_empty() {
                out!("No central path: the shadow axis misses the Earth.");
                return Ok(());
            }
            out!(
                "{:<12}{:<24}{:<24}{:<24}{:>7}{:>5}{:>5}{:>7}{:>11}",
                "UT",
                "northern limit",
                "southern limit",
                "central line",
                "ratio",
                "alt",
                "az",
                "width",
                "duration"
            );
            let pos = |p: Option<LatLon>| p.map_or_else(|| "-".to_string(), place);
            for r in rows {
                out!(
                    "{:<12}{:<24}{:<24}{:<24}{:>7.4}{:>5.0}{:>5.0}{:>7}{:>11}",
                    clock(r.ut),
                    pos(r.north),
                    pos(r.south),
                    place(r.central),
                    r.ratio,
                    r.sun_altitude_deg,
                    r.sun_azimuth_deg,
                    r.width_km.map_or("-".into(), |w| format!("{w:.0}")),
                    r.duration_s.map_or("-".into(), duration)
                );
            }
        }
        Command::Map {
            date,
            output,
            grid,
            width,
        } => {
            let f = find(c, &eph, date)?;
            let rows = path(&f.besselian, 2.0)?;
            let g = render::magnitude_grid(&f.besselian, *grid)?;
            let subtitle = format!(
                "Greatest eclipse {} UT · magnitude {:.4}{} · JPL DE ephemeris · computed with umbra",
                &clock(f.greatest.ut)[..8],
                f.greatest.magnitude,
                f.greatest
                    .duration_s
                    .map_or(String::new(), |d| format!(" · central duration {}", duration(d)))
            );
            let word = kind_word(f.greatest.kind);
            let title = format!(
                "{}{} solar eclipse, {}",
                word[..1].to_uppercase(),
                &word[1..],
                &f.greatest.ut.to_string()[..10]
            );
            let svg = render::svg_map(&render::MapInput {
                title,
                subtitle,
                greatest: &f.greatest,
                rows: &rows,
                grid: &g,
                width: *width,
            });
            write_file(output, svg.as_bytes())?;
            eprintln!("wrote {}", output.display());
        }
        Command::Trim { .. } => {}
    }
    Ok(())
}

fn print_local(l: &Circumstances) {
    let kind = match l.kind {
        LocalKind::Partial => "partial",
        LocalKind::Total => "total",
        LocalKind::Annular => "annular",
    };
    out!(
        "At {}: {kind} eclipse, magnitude {:.3}, {:.1}% of the Sun covered",
        place(LatLon {
            lat: l.observer.lat_deg,
            lon: l.observer.lon_deg
        }),
        l.magnitude,
        l.obscuration * 100.0
    );
    let phase = if l.kind == LocalKind::Annular {
        "annularity"
    } else {
        "totality"
    };
    let ev = |name: &str, e: Option<Event>| {
        if let Some(e) = e {
            let below = if e.sun_altitude_deg < 0.0 {
                "  (Sun below horizon)"
            } else {
                ""
            };
            out!(
                "  {name:<24}{} UT   Sun alt {:>5.1}°  az {:>5.1}°{below}",
                clock(e.ut),
                e.sun_altitude_deg,
                e.sun_azimuth_deg
            );
        }
    };
    ev("partial begins (C1)", l.c1);
    ev(&format!("{phase} begins (C2)"), l.c2);
    ev("maximum", Some(l.max));
    ev(&format!("{phase} ends (C3)"), l.c3);
    ev("partial ends (C4)", l.c4);
    if let Some(d) = l.central_duration_s {
        out!("  {phase} lasts {}", duration(d));
    }
}
