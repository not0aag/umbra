//! Validation against published, independently computed eclipse data.
//!
//! Every expected value below is copied from a public source, named next
//! to it; see `tests/data/README.md` for provenance and retrieval dates.
//! Tolerances are set from the stated precision of each source (NASA
//! tables print 0.1′ ≈ 0.19 km and whole seconds; USNO prints 0.1 s) plus
//! the known differences between ephemerides and limb models, and are
//! explained in `docs/VALIDATION.md`.

// Helpers here are test code too; a failed expectation should panic.
#![allow(clippy::expect_used, clippy::unwrap_used)]

use umbra::besselian::{Besselian, Convention, FitOptions};
use umbra::ephemeris::Ephemeris;
use umbra::geo::{Observer, distance_km};
use umbra::local::{LocalKind, circumstances, visible_magnitude};
use umbra::path::{EclipseKind, LatLon, central_point, central_span, greatest, limit_points, path};
use umbra::search::{eclipse_near, eclipses_between};
use umbra::spk::Spk;
use umbra::time::{DeltaT, Tt, Ut};

const FIXTURE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/de421-2017-2030.bsp");

fn eph() -> Ephemeris {
    Ephemeris::new(Spk::open(FIXTURE).expect("fixture opens")).expect("fixture has Sun, Moon, Earth")
}

/// Parses NASA's "25 17.2N" / "104 08.3W" degree-minute notation.
fn dm(s: &str) -> f64 {
    let s = s.trim();
    let (body, hemi) = s.split_at(s.len() - 1);
    let mut it = body.split_whitespace();
    let d: f64 = it.next().and_then(|v| v.parse().ok()).expect("degrees");
    let m: f64 = it.next().and_then(|v| v.parse().ok()).expect("minutes");
    let v = d + m / 60.0;
    if hemi == "S" || hemi == "W" { -v } else { v }
}

fn ll(lat: &str, lon: &str) -> LatLon {
    LatLon {
        lat: dm(lat),
        lon: dm(lon),
    }
}

fn km(a: LatLon, b: LatLon) -> f64 {
    distance_km(a.lat, a.lon, b.lat, b.lon)
}

fn seconds(ut: Ut, hms: &str) -> f64 {
    // Difference in seconds between `ut` and HH:MM:SS(.s) on the same UT day.
    let parts: Vec<f64> = hms.split(':').map(|p| p.parse().expect("number")).collect();
    let target = parts[0] * 3600.0 + parts[1] * 60.0 + parts[2];
    let day_seconds = (ut.0 + 0.5).fract() * 86_400.0;
    day_seconds - target
}

fn fit(e: &Ephemeris, date_hour: &str, dt: f64) -> Besselian {
    let t0 = Tt(Ut::parse(date_hour).expect("date").0);
    Besselian::fit(e, t0, DeltaT::Fixed(dt), 4.0).expect("fit")
}

// NASA path tables (Espenak, NASA GSFC). "Eclipse Predictions by Fred
// Espenak, NASA's GSFC". Columns: UT, northern limit, southern limit,
// central line, Moon/Sun ratio, Sun altitude, path width (km), duration.
//
// The two tables were computed from different ephemerides, which sets how
// closely Umbra (DE421) can agree with each: the 2017 table from JPL DE405,
// the 2024 table from the analytic VSOP87/ELP2000-85 theories (both stated
// on the tables' pages). Against DE405 positions agree to 0.13 km; against
// VSOP87/ELP the whole 2024 track sits 0.5 to 1.2 km east of Umbra's, a
// uniform offset rather than a shape difference.

struct Row {
    ut: &'static str,
    north: (&'static str, &'static str),
    south: (&'static str, &'static str),
    central: (&'static str, &'static str),
    ratio: f64,
    alt: f64,
    width: f64,
    duration: &'static str,
}

fn mmss(s: &str) -> f64 {
    // "04m28.2s"
    let (m, rest) = s.split_once('m').expect("m");
    m.parse::<f64>().expect("min") * 60.0 + rest.trim_end_matches('s').parse::<f64>().expect("sec")
}

fn check_rows(b: &Besselian, date: &str, rows: &[Row], max_km: f64) {
    for r in rows {
        let ut = Ut::parse(&format!("{date}T{}Z", r.ut)).expect("time");
        let t = b.hours_from_ut(ut);
        let c = central_point(b, t).expect("central point");
        let (n, s) = limit_points(b, t);
        let (n, s) = (n.expect("north limit"), s.expect("south limit"));
        let dc = km(c, ll(r.central.0, r.central.1));
        let dn = km(n, ll(r.north.0, r.north.1));
        let ds = km(s, ll(r.south.0, r.south.1));
        eprintln!(
            "path {date} {}: central {dc:.2} km, north {dn:.2} km, south {ds:.2} km",
            r.ut
        );
        assert!(
            dc < max_km && dn < max_km && ds < max_km,
            "{date} {}: central {dc:.2} km, north {dn:.2} km, south {ds:.2} km",
            r.ut
        );
        let rows = path(b, 1.0).expect("path");
        let row = rows
            .iter()
            .min_by(|a, z| (a.t - t).abs().total_cmp(&(z.t - t).abs()))
            .expect("row");
        assert!((row.t - t).abs() < 1e-6, "{date} {}: no row at that minute", r.ut);
        assert!(
            (row.ratio - r.ratio).abs() < 0.0006,
            "{date} {}: ratio {:.4} vs {}",
            r.ut,
            row.ratio,
            r.ratio
        );
        assert!(
            (row.sun_altitude_deg - r.alt).abs() < 0.6,
            "{date} {}: altitude {:.1} vs {}",
            r.ut,
            row.sun_altitude_deg,
            r.alt
        );
        let w = row.width_km.expect("width");
        assert!(
            (w - r.width).abs() < 1.5,
            "{date} {}: width {w:.1} vs {}",
            r.ut,
            r.width
        );
        let d = row.duration_s.expect("duration");
        let expect = mmss(r.duration);
        eprintln!(
            "path {date} {}: ratio {:+.4}, alt {:+.1}°, width {:+.1} km, duration {:+.1} s",
            r.ut,
            row.ratio - r.ratio,
            row.sun_altitude_deg - r.alt,
            w - r.width,
            d - expect
        );
        assert!(
            (d - expect).abs() < 0.6,
            "{date} {}: duration {d:.1} s vs {expect}",
            r.ut
        );
    }
}

#[test]
fn nasa_path_table_2024_april_8() {
    let e = eph();
    let b = fit(&e, "2024-04-08T18:00Z", 70.6); // ΔT used by the table
    assert!(b.max_residual < 1e-7, "fit residual {}", b.max_residual);
    let rows = [
        Row {
            ut: "17:00",
            north: ("02 11.8N", "130 32.7W"),
            south: ("01 13.2N", "128 50.5W"),
            central: ("01 42.7N", "129 41.2W"),
            ratio: 1.050,
            alt: 35.0,
            width: 190.0,
            duration: "03m19.3s",
        },
        Row {
            ut: "17:30",
            north: ("11 58.3N", "117 59.4W"),
            south: ("10 54.4N", "116 26.3W"),
            central: ("11 26.4N", "117 12.6W"),
            ratio: 1.055,
            alt: 55.0,
            width: 202.0,
            duration: "04m02.7s",
        },
        Row {
            ut: "18:00",
            north: ("20 53.8N", "109 30.6W"),
            south: ("19 44.6N", "108 01.5W"),
            central: ("20 19.2N", "108 45.8W"),
            ratio: 1.056,
            alt: 67.0,
            width: 201.0,
            duration: "04m24.2s",
        },
        Row {
            ut: "18:30",
            north: ("29 32.2N", "101 11.9W"),
            south: ("28 15.1N", "099 49.8W"),
            central: ("28 53.6N", "100 30.7W"),
            ratio: 1.056,
            alt: 68.0,
            width: 195.0,
            duration: "04m27.0s",
        },
        Row {
            ut: "19:00",
            north: ("38 03.8N", "090 18.7W"),
            south: ("36 36.0N", "089 14.5W"),
            central: ("37 19.7N", "089 46.6W"),
            ratio: 1.055,
            alt: 57.0,
            width: 186.0,
            duration: "04m10.0s",
        },
        Row {
            ut: "19:30",
            north: ("46 11.6N", "071 24.2W"),
            south: ("44 33.8N", "071 13.8W"),
            central: ("45 22.4N", "071 19.7W"),
            ratio: 1.050,
            alt: 38.0,
            width: 173.0,
            duration: "03m29.1s",
        },
    ];
    check_rows(&b, "2024-04-08", &rows, 1.3);

    // Greatest eclipse: 18:17:18.3 UT at 25°17.2′N 104°08.3′W (table).
    let g = greatest(&b).expect("greatest");
    assert_eq!(g.kind, EclipseKind::Total);
    assert!(seconds(g.ut, "18:17:18.3").abs() < 1.0, "greatest eclipse at {}", g.ut);
    let place = g.place.expect("central");
    let d = km(place, ll("25 17.2N", "104 08.3W"));
    eprintln!("greatest 2024: {} at {d:.2} km", g.ut);
    assert!(d < 1.3, "greatest eclipse {d:.2} km away");
    assert!((g.magnitude - 1.0566).abs() < 0.0002); // catalog magnitude
    assert!((g.gamma - 0.3431).abs() < 0.0001); // catalog gamma
    assert!((g.duration_s.expect("duration") - mmss("04m28.2s")).abs() < 0.6);

    // Ends of the central line ("Limits" rows), where the axis grazes the
    // Earth at sunrise and sunset: very sensitive to everything, so 5 km.
    let (ta, tb) = central_span(&b).expect("central");
    let start = central_point(&b, ta + 1e-7).expect("start");
    let end = central_point(&b, tb - 1e-7).expect("end");
    let (ds, de) = (
        km(start, ll("07 49.5S", "158 31.9W")),
        km(end, ll("47 37.0N", "019 47.2W")),
    );
    eprintln!("central line ends 2024: {ds:.2} km, {de:.2} km");
    assert!(ds < 5.0 && de < 5.0, "ends {start:?} {end:?}");
}

#[test]
fn nasa_path_table_2017_august_21() {
    let e = eph();
    let b = fit(&e, "2017-08-21T18:00Z", 68.4);
    let rows = [
        Row {
            ut: "17:00",
            north: ("44 45.1N", "142 02.8W"),
            south: ("44 02.9N", "140 57.8W"),
            central: ("44 24.1N", "141 29.7W"),
            ratio: 1.023,
            alt: 24.0,
            width: 87.0,
            duration: "01m30.9s",
        },
        Row {
            ut: "17:30",
            north: ("44 36.7N", "114 39.0W"),
            south: ("43 38.2N", "114 28.1W"),
            central: ("44 07.4N", "114 33.3W"),
            ratio: 1.028,
            alt: 47.0,
            width: 105.0,
            duration: "02m14.0s",
        },
        Row {
            ut: "18:00",
            north: ("41 20.0N", "098 08.9W"),
            south: ("40 20.6N", "098 27.7W"),
            central: ("40 50.3N", "098 18.3W"),
            ratio: 1.030,
            alt: 60.0,
            width: 112.0,
            duration: "02m35.7s",
        },
        Row {
            ut: "18:26",
            north: ("37 21.0N", "087 12.1W"),
            south: ("36 25.5N", "087 46.7W"),
            central: ("36 53.3N", "087 29.5W"),
            ratio: 1.031,
            alt: 64.0,
            width: 115.0,
            duration: "02m40.1s",
        },
        Row {
            ut: "19:00",
            north: ("30 59.9N", "074 34.9W"),
            south: ("30 12.4N", "075 21.3W"),
            central: ("30 36.2N", "074 58.2W"),
            ratio: 1.029,
            alt: 57.0,
            width: 114.0,
            duration: "02m26.8s",
        },
    ];
    check_rows(&b, "2017-08-21", &rows, 0.3);
    let g = greatest(&b).expect("greatest");
    assert!(seconds(g.ut, "18:25:31.8").abs() < 1.0, "greatest eclipse at {}", g.ut);
    // Greatest eclipse: 18:25:31.8 UT at 36°58.0′N 087°40.3′W (table).
    let d = km(g.place.expect("central"), ll("36 58.0N", "087 40.3W"));
    eprintln!("greatest 2017: {} at {d:.2} km", g.ut);
    assert!(d < 0.3, "greatest eclipse {d:.2} km away");
    let (ta, tb) = central_span(&b).expect("central");
    let start = central_point(&b, ta + 1e-7).expect("start");
    let end = central_point(&b, tb - 1e-7).expect("end");
    let (ds, de) = (
        km(start, ll("39 44.2N", "171 35.4W")),
        km(end, ll("11 01.2N", "027 26.5W")),
    );
    eprintln!("central line ends 2017: {ds:.2} km, {de:.2} km");
    assert!(ds < 5.0 && de < 5.0, "ends {start:?} {end:?}");
    assert!((g.gamma - 0.4367).abs() < 0.0001);
    assert!((g.magnitude - 1.0306).abs() < 0.0002);
    assert!((g.width_km.expect("width") - 115.0).abs() < 1.5);
}

// NASA catalog, "Solar Eclipses: 2021 to 2030" (decade table): date, TD of
// greatest eclipse, type, magnitude, central duration.

#[test]
fn nasa_catalog_2021_to_2030() {
    let e = eph();
    let expected: [(&str, &str, EclipseKind, f64, Option<&str>); 22] = [
        ("2021-06-10", "10:43:06", EclipseKind::Annular, 0.943, Some("03m51s")),
        ("2021-12-04", "07:34:38", EclipseKind::Total, 1.037, Some("01m54s")),
        ("2022-04-30", "20:42:36", EclipseKind::Partial, 0.640, None),
        ("2022-10-25", "11:01:19", EclipseKind::Partial, 0.862, None),
        ("2023-04-20", "04:17:55", EclipseKind::Hybrid, 1.013, Some("01m16s")),
        ("2023-10-14", "18:00:40", EclipseKind::Annular, 0.952, Some("05m17s")),
        ("2024-04-08", "18:18:29", EclipseKind::Total, 1.057, Some("04m28s")),
        ("2024-10-02", "18:46:13", EclipseKind::Annular, 0.933, Some("07m25s")),
        ("2025-03-29", "10:48:36", EclipseKind::Partial, 0.938, None),
        ("2025-09-21", "19:43:04", EclipseKind::Partial, 0.855, None),
        ("2026-02-17", "12:13:05", EclipseKind::Annular, 0.963, Some("02m20s")),
        ("2026-08-12", "17:47:05", EclipseKind::Total, 1.039, Some("02m18s")),
        ("2027-02-06", "16:00:47", EclipseKind::Annular, 0.928, Some("07m51s")),
        ("2027-08-02", "10:07:49", EclipseKind::Total, 1.079, Some("06m23s")),
        ("2028-01-26", "15:08:58", EclipseKind::Annular, 0.921, Some("10m27s")),
        ("2028-07-22", "02:56:39", EclipseKind::Total, 1.056, Some("05m10s")),
        ("2029-01-14", "17:13:47", EclipseKind::Partial, 0.871, None),
        ("2029-06-12", "04:06:13", EclipseKind::Partial, 0.458, None),
        ("2029-07-11", "15:37:18", EclipseKind::Partial, 0.230, None),
        ("2029-12-05", "15:03:57", EclipseKind::Partial, 0.891, None),
        ("2030-06-01", "06:29:13", EclipseKind::Annular, 0.944, Some("05m21s")),
        ("2030-11-25", "06:51:37", EclipseKind::Total, 1.047, Some("03m44s")),
    ];
    let found = eclipses_between(
        &e,
        Ut::parse("2021-01-01").expect("date"),
        Ut::parse("2031-01-01").expect("date"),
        DeltaT::Model,
    )
    .expect("search");
    assert_eq!(found.len(), expected.len(), "number of eclipses");
    for (f, (date, td, kind, mag, dur)) in found.iter().zip(expected) {
        let g = &f.greatest;
        // Greatest eclipse in TT does not depend on ΔT, so compare in TD.
        let td_as_ut = Ut(g.tt.0);
        assert!(td_as_ut.to_string().starts_with(date), "{date}: found {td_as_ut}");
        eprintln!(
            "catalog {date}: TD {:+.1} s, magnitude {:+.4}, duration {:?}",
            seconds(td_as_ut, td),
            g.magnitude - mag,
            dur.zip(g.duration_s)
                .map(|(d, o)| ((o - mmss(d)) * 10.0).round() / 10.0)
        );
        assert!(seconds(td_as_ut, td).abs() < 2.0, "{date}: TD {td_as_ut} vs {td}");
        assert_eq!(g.kind, kind, "{date}");
        assert!(
            (g.magnitude - mag).abs() < 0.0011,
            "{date}: magnitude {:.4} vs {mag}",
            g.magnitude
        );
        match (dur, g.duration_s) {
            (Some(d), Some(ours)) => assert!((ours - mmss(d)).abs() < 1.6, "{date}: duration {ours:.1} vs {d}"),
            (None, None) => {}
            (d, ours) => panic!("{date}: duration {ours:?} vs {d:?}"),
        }
    }
}

// U.S. Naval Observatory, Astronomical Applications API v4.0.1, "solar
// eclipse: local circumstances", height 0 m. The API states the ΔT it used.

struct Usno {
    date: &'static str,
    lat: f64,
    lon: f64,
    delta_t: f64,
    kind: LocalKind,
    c1: Option<&'static str>,
    c2: Option<&'static str>,
    max: &'static str,
    c3: Option<&'static str>,
    c4: Option<&'static str>,
    magnitude: f64,
    duration: Option<f64>,
}

fn check_usno(u: &Usno) {
    let e = eph();
    let found = eclipse_near(
        &e,
        Ut(Ut::parse(u.date).expect("date").0 + 0.5),
        DeltaT::Fixed(u.delta_t),
        FitOptions::default(),
    )
    .expect("eclipse");
    let obs = Observer::new(u.lat, u.lon, 0.0).expect("observer");
    let c = circumstances(&found.besselian, &obs).expect("solve").expect("eclipsed");
    assert_eq!(c.kind, u.kind, "{} {}", u.date, u.lat);
    let check = |name: &str, ours: Option<Ut>, theirs: Option<&str>, tol: f64| match (ours, theirs) {
        (Some(o), Some(t)) => {
            let d = seconds(o, t);
            eprintln!("usno {} {:.2} {name}: {d:+.1} s", u.date, u.lat);
            assert!(d.abs() < tol, "{} {name}: {o} vs {t} ({d:+.1} s)", u.date);
        }
        (_, None) => {}
        (None, Some(t)) => panic!("{} {name}: missing, USNO {t}", u.date),
    };
    // Partial contacts: 3 s. Total contacts depend on the limb model
    // (see docs/VALIDATION.md), 4 s.
    check("C1", c.c1.map(|x| x.ut), u.c1, 3.0);
    check("C2", c.c2.map(|x| x.ut), u.c2, 4.0);
    check("max", Some(c.max.ut), Some(u.max), 2.0);
    check("C3", c.c3.map(|x| x.ut), u.c3, 4.0);
    check("C4", c.c4.map(|x| x.ut), u.c4, 3.0);
    eprintln!(
        "usno {} {:.2} magnitude {:+.4} duration {:?}",
        u.date,
        u.lat,
        c.magnitude - u.magnitude,
        c.central_duration_s
            .zip(u.duration)
            .map(|(a, b)| ((a - b) * 10.0).round() / 10.0)
    );
    assert!(
        (c.magnitude - u.magnitude).abs() < 0.0015,
        "{} magnitude {:.4} vs {}",
        u.date,
        c.magnitude,
        u.magnitude
    );
    if let (Some(ours), Some(theirs)) = (c.central_duration_s, u.duration) {
        assert!((ours - theirs).abs() < 7.0, "{} duration {ours:.1} vs {theirs}", u.date);
    }
}

#[test]
fn usno_dallas_2024() {
    check_usno(&Usno {
        date: "2024-04-08",
        lat: 32.78,
        lon: -96.80,
        delta_t: 72.8,
        kind: LocalKind::Total,
        c1: Some("17:23:14.7"),
        c2: Some("18:40:37.9"),
        max: "18:42:32.9",
        c3: Some("18:44:29.8"),
        c4: Some("20:02:35.5"),
        magnitude: 1.015,
        duration: Some(231.9),
    });
}

#[test]
fn usno_toronto_2024_partial() {
    check_usno(&Usno {
        date: "2024-04-08",
        lat: 43.65,
        lon: -79.38,
        delta_t: 72.8,
        kind: LocalKind::Partial,
        c1: Some("18:04:55.5"),
        c2: None,
        max: "19:19:50.8",
        c3: None,
        c4: Some("20:31:35.7"),
        magnitude: 0.998,
        duration: None,
    });
}

#[test]
fn usno_montreal_2024() {
    check_usno(&Usno {
        date: "2024-04-08",
        lat: 45.50,
        lon: -73.57,
        delta_t: 72.8,
        kind: LocalKind::Total,
        c1: Some("18:14:24.1"),
        c2: Some("19:26:43.9"),
        max: "19:27:27.7",
        c3: Some("19:28:13.0"),
        c4: Some("20:36:47.0"),
        magnitude: 1.002,
        duration: Some(89.1),
    });
}

#[test]
fn usno_nashville_2017() {
    check_usno(&Usno {
        date: "2017-08-21",
        lat: 36.16,
        lon: -86.78,
        delta_t: 69.4,
        kind: LocalKind::Total,
        c1: Some("16:58:31.0"),
        c2: Some("18:27:24.6"),
        max: "18:28:22.3",
        c3: Some("18:29:21.7"),
        c4: Some("19:54:00.9"),
        magnitude: 1.005,
        duration: Some(117.1),
    });
}

#[test]
fn usno_albuquerque_2023_annular() {
    check_usno(&Usno {
        date: "2023-10-14",
        lat: 35.08,
        lon: -106.65,
        delta_t: 72.5,
        kind: LocalKind::Annular,
        c1: Some("15:13:13.6"),
        c2: Some("16:34:32.0"),
        max: "16:36:54.5",
        c3: Some("16:39:18.8"),
        c4: Some("18:09:23.8"),
        magnitude: 0.970,
        duration: Some(286.9),
    });
}

#[test]
fn usno_valladolid_2026_sets_eclipsed() {
    let u = Usno {
        date: "2026-08-12",
        lat: 41.65,
        lon: -4.72,
        delta_t: 74.0,
        kind: LocalKind::Total,
        c1: Some("17:34:28.0"),
        c2: Some("18:29:47.8"),
        max: "18:30:32.1",
        c3: Some("18:31:18.3"),
        c4: None,
        magnitude: 1.007,
        duration: Some(90.5),
    };
    check_usno(&u);
    // USNO: the Sun sets (19:23) before fourth contact.
    let e = eph();
    let f = eclipse_near(
        &e,
        Ut::parse("2026-08-12T12:00").expect("date"),
        DeltaT::Fixed(74.0),
        FitOptions::default(),
    )
    .expect("eclipse");
    let c = circumstances(&f.besselian, &Observer::new(u.lat, u.lon, 0.0).expect("obs"))
        .expect("solve")
        .expect("eclipsed");
    assert!(c.c4.expect("C4").sun_altitude_deg < 0.0);
    assert!(c.max.sun_altitude_deg > 0.0);
}

// Internal consistency.

#[test]
fn apparent_and_geometric_conventions_agree_within_a_kilometre() {
    let e = eph();
    let t0 = Tt(Ut::parse("2024-04-08T18:00Z").expect("date").0);
    let a = Besselian::fit(&e, t0, DeltaT::Fixed(70.6), 4.0).expect("fit");
    let opts = FitOptions {
        convention: Convention::Geometric,
        ..FitOptions::default()
    };
    let b = Besselian::fit_with(&e, t0, DeltaT::Fixed(70.6), 4.0, opts).expect("fit");
    for t in [-1.0, 0.0, 1.0] {
        let d = km(central_point(&a, t).expect("a"), central_point(&b, t).expect("b"));
        assert!(d > 0.3 && d < 1.0, "conventions differ by {d:.3} km at t = {t}");
    }
}

#[test]
fn a_place_on_the_central_line_sees_the_longest_totality() {
    let e = eph();
    let b = fit(&e, "2024-04-08T18:00Z", 70.6);
    let t = b.hours_from_ut(Ut::parse("2024-04-08T18:30Z").expect("time"));
    let c = central_point(&b, t).expect("central");
    let (n, _) = limit_points(&b, t);
    let n = n.expect("north");
    let dur = |f: f64| {
        let p = Observer::new(c.lat + f * (n.lat - c.lat), c.lon + f * (n.lon - c.lon), 0.0).expect("obs");
        circumstances(&b, &p)
            .expect("solve")
            .and_then(|x| x.central_duration_s)
            .unwrap_or(0.0)
    };
    let (d0, d5, d9) = (dur(0.0), dur(0.5), dur(0.9));
    assert!(d0 > d5 && d5 > d9 && d9 > 0.0, "{d0} {d5} {d9}");
    // Just outside the northern limit there is no totality.
    assert_eq!(dur(1.02), 0.0);
}

#[test]
fn night_side_and_far_away_places_see_nothing() {
    let e = eph();
    let b = fit(&e, "2024-04-08T18:00Z", 70.6);
    // Sydney was in darkness: the geometry projects it inside the
    // penumbra (as USNO's API also reports below-horizon contacts), but
    // the Sun is down throughout, so nothing is visible.
    let sydney = Observer::new(-33.87, 151.21, 0.0).expect("obs");
    let c = circumstances(&b, &sydney).expect("solve");
    assert!(c.is_none_or(|c| c.max.sun_altitude_deg < 0.0));
    assert_eq!(visible_magnitude(&b, &sydney).expect("solve"), 0.0);
    // Punta Arenas was in daylight, over 7000 km south of the path and
    // outside the penumbra (radius ~0.55 Earth radii, ~3500 km).
    let punta_arenas = Observer::new(-53.16, -70.91, 0.0).expect("obs");
    assert!(circumstances(&b, &punta_arenas).expect("solve").is_none());
}

#[test]
fn errors_are_reported_not_panicked() {
    let e = eph();
    assert!(
        eclipses_between(
            &e,
            Ut::parse("1990-01-01").expect("d"),
            Ut::parse("1991-01-01").expect("d"),
            DeltaT::Model
        )
        .is_err()
    );
    assert!(
        eclipse_near(
            &e,
            Ut::parse("2024-04-20").expect("d"),
            DeltaT::Model,
            FitOptions::default()
        )
        .is_err()
    );
    assert!(Spk::from_bytes(b"not an ephemeris").is_err());
}
