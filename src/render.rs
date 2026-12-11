//! Maps: a grid of the eclipse magnitude seen across the Earth, contour
//! lines through it, and a self-contained SVG map of the whole eclipse.
//!
//! The magnitude grid is the expensive part (one local-circumstance solve
//! per cell) and is computed in parallel with rayon. Land outlines are the
//! public-domain Natural Earth 1:110m land polygons, embedded at build time.

use crate::Error;
use crate::besselian::Besselian;
use crate::geo::Observer;
use crate::local::visible_magnitude;
use crate::path::{Greatest, LatLon, PathPoint};
use rayon::prelude::*;
use std::fmt::Write as _;

const LAND: &str = include_str!("../assets/ne_110m_land.txt");

/// Visible magnitude sampled on a regular longitude/latitude grid.
#[derive(Debug, Clone)]
pub struct MagnitudeGrid {
    /// Longitude of the first column, degrees.
    pub lon0: f64,
    /// Latitude of the first row, degrees.
    pub lat0: f64,
    /// Spacing in both directions, degrees.
    pub step: f64,
    /// Number of columns.
    pub nx: usize,
    /// Number of rows.
    pub ny: usize,
    /// Row-major values, `ny * nx`.
    pub values: Vec<f64>,
}

impl MagnitudeGrid {
    /// Value at column `i`, row `j`.
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.values[j * self.nx + i]
    }
}

/// Computes the visible magnitude on a global grid with spacing `step`
/// degrees (cell centres from −180 + step/2).
///
/// # Errors
/// [`Error::InvalidInput`] for a step outside 0.1°–10°; numerical failures.
pub fn magnitude_grid(b: &Besselian, step: f64) -> Result<MagnitudeGrid, Error> {
    if !(0.1..=10.0).contains(&step) {
        return Err(Error::InvalidInput(format!(
            "grid step {step}° must be between 0.1 and 10"
        )));
    }
    let nx = (360.0 / step).round() as usize;
    let ny = (180.0 / step).round() as usize;
    let (lon0, lat0) = (-180.0 + step / 2.0, -90.0 + step / 2.0);
    let rows: Result<Vec<Vec<f64>>, Error> = (0..ny)
        .into_par_iter()
        .map(|j| {
            let lat = lat0 + j as f64 * step;
            (0..nx)
                .map(|i| {
                    let obs = Observer {
                        lat_deg: lat,
                        lon_deg: lon0 + i as f64 * step,
                        height_m: 0.0,
                    };
                    visible_magnitude(b, &obs)
                })
                .collect()
        })
        .collect();
    Ok(MagnitudeGrid {
        lon0,
        lat0,
        step,
        nx,
        ny,
        values: rows?.concat(),
    })
}

/// Contour segments of the grid at `level`, by marching squares with
/// linear interpolation. Each segment is a pair of (lon, lat) points.
/// Ambiguous saddle cells are resolved by the cell's mean value.
pub fn contour_segments(g: &MagnitudeGrid, level: f64) -> Vec<[[f64; 2]; 2]> {
    let mut out = Vec::new();
    let pos = |i: usize, j: usize| [g.lon0 + i as f64 * g.step, g.lat0 + j as f64 * g.step];
    let lerp = |a: [f64; 2], va: f64, b: [f64; 2], vb: f64| {
        let f = (level - va) / (vb - va);
        [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])]
    };
    // A global grid wraps: the last column's right neighbour is column 0.
    let wraps = (g.nx as f64 * g.step - 360.0).abs() < 1e-9;
    let columns = if wraps { g.nx } else { g.nx.saturating_sub(1) };
    for j in 0..g.ny.saturating_sub(1) {
        for i in 0..columns {
            // Corners counter-clockwise from bottom-left; edge k joins
            // corner k to corner k+1.
            let c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)];
            let v = c.map(|(a, b)| g.get(a % g.nx, b));
            let p = c.map(|(a, b)| pos(a, b));
            let idx = v
                .iter()
                .enumerate()
                .fold(0u8, |acc, (k, x)| acc | (u8::from(*x >= level) << k));
            if idx == 0 || idx == 15 {
                continue;
            }
            let e = |k: usize| {
                let n = (k + 1) % 4;
                lerp(p[k], v[k], p[n], v[n])
            };
            let mean_above = v.iter().sum::<f64>() / 4.0 >= level;
            let pairs: &[(usize, usize)] = match idx {
                1 | 14 => &[(3, 0)],
                2 | 13 => &[(0, 1)],
                3 | 12 => &[(3, 1)],
                4 | 11 => &[(1, 2)],
                6 | 9 => &[(0, 2)],
                7 | 8 => &[(2, 3)],
                5 => {
                    if mean_above {
                        &[(0, 1), (2, 3)]
                    } else {
                        &[(3, 0), (1, 2)]
                    }
                }
                10 => {
                    if mean_above {
                        &[(3, 0), (1, 2)]
                    } else {
                        &[(0, 1), (2, 3)]
                    }
                }
                _ => &[],
            };
            for &(a, b) in pairs {
                out.push([e(a), e(b)]);
            }
        }
    }
    out
}

/// What to draw.
#[derive(Debug, Clone)]
pub struct MapInput<'a> {
    /// Title line.
    pub title: String,
    /// Second line (data source and method).
    pub subtitle: String,
    /// Greatest eclipse.
    pub greatest: &'a Greatest,
    /// Path table (empty for partial eclipses).
    pub rows: &'a [PathPoint],
    /// Magnitude grid.
    pub grid: &'a MagnitudeGrid,
    /// Output width in pixels.
    pub width: f64,
}

struct Projection {
    lon_min: f64,
    lat_max: f64,
    scale: f64,
    cos0: f64,
    top: f64,
}

impl Projection {
    /// Position of a point, wrapping longitude into the window, which may
    /// run past ±180°.
    fn xy(&self, lon: f64, lat: f64) -> (f64, f64) {
        self.raw((lon - self.lon_min).rem_euclid(360.0) + self.lon_min, lat)
    }
    /// Position without wrapping (for polygons drawn at several offsets).
    fn raw(&self, lon: f64, lat: f64) -> (f64, f64) {
        (
            (lon - self.lon_min) * self.cos0 * self.scale,
            self.top + (self.lat_max - lat) * self.scale,
        )
    }
}

/// The smallest longitude window and latitude band holding every cell
/// with a visible eclipse, padded. Longitudes are taken from cells below
/// 75° latitude (they lose meaning near the poles), and the window is the
/// complement of the widest empty gap, so it may run past 180°.
fn bounds(g: &MagnitudeGrid) -> (f64, f64, f64, f64) {
    let mut lons = Vec::new();
    let (mut lat_a, mut lat_b) = (f64::MAX, f64::MIN);
    for j in 0..g.ny {
        let lat = g.lat0 + j as f64 * g.step;
        for i in 0..g.nx {
            if g.get(i, j) > 0.0 {
                lat_a = lat_a.min(lat);
                lat_b = lat_b.max(lat);
                if lat.abs() < 75.0 {
                    lons.push(g.lon0 + i as f64 * g.step);
                }
            }
        }
    }
    if lons.is_empty() {
        return (-180.0, 180.0, -60.0, 75.0);
    }
    lons.sort_by(f64::total_cmp);
    lons.dedup();
    // Widest gap between consecutive longitudes, including the wrap.
    let mut gap = (lons[0] + 360.0 - lons[lons.len() - 1], lons[lons.len() - 1]);
    for w in lons.windows(2) {
        if w[1] - w[0] > gap.0 {
            gap = (w[1] - w[0], w[0]);
        }
    }
    let start = gap.1 + gap.0; // first longitude after the gap
    let span = 360.0 - gap.0;
    let pad = 6.0;
    let (lon_a, width) = if span + 2.0 * pad > 330.0 {
        (-180.0, 360.0)
    } else {
        (start - pad, span + 2.0 * pad)
    };
    let lon_a = (lon_a + 180.0).rem_euclid(360.0) - 180.0;
    (lon_a, lon_a + width, (lat_a - pad).max(-85.0), (lat_b + pad).min(85.0))
}

fn crosses(points: &[LatLon]) -> bool {
    points.windows(2).any(|w| (w[1].lon - w[0].lon).abs() > 180.0)
}

/// Levels drawn and their colours (light to dark, so deeper reads darker).
const LEVELS: [(f64, &str); 4] = [(0.2, "#f6d7a7"), (0.4, "#f2b366"), (0.6, "#e98b2a"), (0.8, "#c8611a")];

/// SVG path data for a line through `pts`. Each point after the first is moved by a multiple of
/// 360° of longitude to the copy nearest the one before it, so a line that crosses the edge of
/// the window runs off the map instead of jumping back across it. If the line leaves the window,
/// a second copy shifted by 360° is drawn so the part that wraps shows up on the other side.
fn polyline(pr: &Projection, pts: impl Iterator<Item = (f64, f64)>) -> String {
    let mut unwrapped: Vec<(f64, f64)> = Vec::new();
    for (lon, lat) in pts {
        let lon = match unwrapped.last() {
            None => (lon - pr.lon_min).rem_euclid(360.0) + pr.lon_min,
            Some(&(prev, _)) => prev + ((lon - prev + 180.0).rem_euclid(360.0) - 180.0),
        };
        unwrapped.push((lon, lat));
    }
    let lon_max = pr.lon_min + 360.0;
    let shifts: &[f64] = if unwrapped.iter().any(|p| p.0 > lon_max) {
        &[0.0, -360.0]
    } else if unwrapped.iter().any(|p| p.0 < pr.lon_min) {
        &[0.0, 360.0]
    } else {
        &[0.0]
    };
    let mut d = String::new();
    for shift in shifts {
        for (k, (lon, lat)) in unwrapped.iter().enumerate() {
            let (x, y) = pr.raw(lon + shift, *lat);
            let _ = write!(d, "{}{x:.1},{y:.1}", if k == 0 { "M" } else { "L" });
        }
    }
    d
}

/// Renders a self-contained SVG map.
pub fn svg_map(input: &MapInput<'_>) -> String {
    let (lon_min, lon_max, lat_min, lat_max) = bounds(input.grid);
    let cos0 = (0.5 * (lat_min + lat_max)).to_radians().cos().max(0.3);
    let w = input.width;
    let scale = w / ((lon_max - lon_min) * cos0);
    let top = 64.0;
    let map_h = (lat_max - lat_min) * scale;
    let h = top + map_h + 44.0;
    let pr = Projection {
        lon_min,
        lat_max,
        scale,
        cos0,
        top,
    };
    let mut s = String::new();
    let _ = write!(
        s,
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w:.0} {h:.0}" width="{w:.0}" height="{h:.0}" font-family="system-ui, -apple-system, Segoe UI, sans-serif">
<title>{title}</title>
<rect width="100%" height="100%" fill="#0b1020"/>
<defs><clipPath id="map"><rect x="0" y="{top}" width="{w:.0}" height="{map_h:.1}"/></clipPath></defs>
<g clip-path="url(#map)">
<rect x="0" y="{top}" width="{w:.0}" height="{map_h:.1}" fill="#0f1a33"/>
"##,
        title = xml(&input.title),
    );
    // Graticule every 15°.
    s.push_str(r##"<g stroke="#22304f" stroke-width="0.6">"##);
    let mut lon = (lon_min / 15.0).ceil() * 15.0;
    while lon <= lon_max {
        let (x, _) = pr.raw(lon, 0.0);
        let _ = write!(
            s,
            r#"<line x1="{x:.1}" y1="{top}" x2="{x:.1}" y2="{:.1}"/>"#,
            top + map_h
        );
        lon += 15.0;
    }
    let mut lat = (lat_min / 15.0).ceil() * 15.0;
    while lat <= lat_max {
        let (_, y) = pr.xy(0.0, lat);
        let _ = write!(s, r#"<line x1="0" y1="{y:.1}" x2="{w:.0}" y2="{y:.1}"/>"#);
        lat += 15.0;
    }
    s.push_str("</g>\n");
    // Land.
    s.push_str(r##"<g fill="#24324f" stroke="#3a4b70" stroke-width="0.5">"##);
    for line in LAND.lines().filter(|l| !l.starts_with('#') && !l.is_empty()) {
        let pts: Vec<(f64, f64)> = line
            .split(' ')
            .filter_map(|pair| {
                let mut it = pair.split(',').filter_map(|v| v.parse::<f64>().ok());
                Some((it.next()?, it.next()?))
            })
            .collect();
        // Draw each ring at whichever of three offsets falls in the window,
        // so windows that run past ±180° are filled.
        let (lo_min, lo_max) = pts
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), p| (a.min(p.0), b.max(p.0)));
        for off in [-360.0, 0.0, 360.0] {
            if lo_max + off < lon_min || lo_min + off > lon_max {
                continue;
            }
            let mut d = String::new();
            for (k, (lo, la)) in pts.iter().enumerate() {
                let (x, y) = pr.raw(lo + off, *la);
                let _ = write!(d, "{}{x:.1},{y:.1}", if k == 0 { "M" } else { "L" });
            }
            let _ = write!(s, r#"<path d="{d}Z"/>"#);
        }
    }
    s.push_str("</g>\n");
    // Path of totality/annularity as a filled band.
    let north: Vec<LatLon> = input.rows.iter().filter_map(|r| r.north).collect();
    let south: Vec<LatLon> = input.rows.iter().filter_map(|r| r.south).collect();
    let central: Vec<LatLon> = input.rows.iter().map(|r| r.central).collect();
    if north.len() > 1 && south.len() > 1 && !crosses(&north) && !crosses(&south) {
        let d = polyline(&pr, north.iter().chain(south.iter().rev()).map(|p| (p.lon, p.lat)));
        let _ = write!(
            s,
            r##"<path d="{d}Z" fill="#ffffff" fill-opacity="0.22" stroke="none"/>"##
        );
    }
    // Magnitude contours.
    for (level, colour) in LEVELS {
        let mut d = String::new();
        for [a, b] in contour_segments(input.grid, level) {
            d.push_str(&polyline(&pr, [(a[0], a[1]), (b[0], b[1])].into_iter()));
        }
        if !d.is_empty() {
            let _ = writeln!(
                s,
                r#"<path d="{d}" fill="none" stroke="{colour}" stroke-width="1.4" stroke-linecap="round"/>"#
            );
        }
    }
    // Limits and central line.
    for (pts, width, dash) in [
        (&north, 1.0, ""),
        (&south, 1.0, ""),
        (&central, 1.6, r#" stroke-dasharray="5 4""#),
    ] {
        for part in crate::geojson::split_antimeridian(pts) {
            let d = polyline(&pr, part.iter().map(|p| (p[0], p[1])));
            let _ = write!(
                s,
                r##"<path d="{d}" fill="none" stroke="#ffffff" stroke-width="{width}"{dash}/>"##
            );
        }
    }
    // Half-hour ticks on the central line.
    for r in input.rows {
        let minutes = ((r.ut.0 + 0.5).fract() * 1440.0).round() as i64;
        let on_tick = ((r.ut.0 + 0.5).fract() * 1440.0 - minutes as f64).abs() < 0.01 && minutes % 30 == 0;
        if on_tick {
            let (x, y) = pr.xy(r.central.lon, r.central.lat);
            let _ = write!(
                s,
                r##"<circle cx="{x:.1}" cy="{y:.1}" r="2.6" fill="#ffffff"/><text x="{:.1}" y="{:.1}" fill="#dfe6f5" font-size="11">{:02}:{:02}</text>"##,
                x + 5.0,
                y - 6.0,
                minutes / 60 % 24,
                minutes % 60
            );
        }
    }
    if let Some(p) = input.greatest.place {
        let (x, y) = pr.xy(p.lon, p.lat);
        let _ = write!(
            s,
            r##"<circle cx="{x:.1}" cy="{y:.1}" r="6" fill="none" stroke="#ffd166" stroke-width="2"/><circle cx="{x:.1}" cy="{y:.1}" r="1.8" fill="#ffd166"/>"##
        );
    }
    s.push_str("</g>\n");
    // Title and legend.
    let _ = write!(
        s,
        r##"<text x="16" y="28" fill="#f4f6fb" font-size="20" font-weight="600">{}</text>
<text x="16" y="50" fill="#9fb0d0" font-size="12.5">{}</text>
"##,
        xml(&input.title),
        xml(&input.subtitle)
    );
    let ly = top + map_h + 26.0;
    let mut lx = 16.0;
    let _ = write!(
        s,
        r##"<text x="{lx}" y="{ly}" fill="#9fb0d0" font-size="12">Deepest visible eclipse (magnitude):</text>"##
    );
    lx += 222.0;
    for (level, colour) in LEVELS {
        let _ = write!(
            s,
            r##"<line x1="{lx}" y1="{:.1}" x2="{:.1}" y2="{:.1}" stroke="{colour}" stroke-width="3"/><text x="{:.1}" y="{ly}" fill="#dfe6f5" font-size="12">{level:.1}</text>"##,
            ly - 4.0,
            lx + 18.0,
            ly - 4.0,
            lx + 23.0
        );
        lx += 52.0;
    }
    let _ = write!(
        s,
        r##"<text x="{:.0}" y="{ly}" fill="#6f7f9f" font-size="11" text-anchor="end">Land: Natural Earth (public domain)</text>
</svg>
"##,
        w - 16.0
    );
    s
}

fn xml(t: &str) -> String {
    t.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cone() -> MagnitudeGrid {
        // A cone: value 1 at the centre falling to 0 at distance 10°.
        let (nx, ny, step) = (41, 41, 1.0);
        let mut values = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let (x, y) = (i as f64 - 20.0, j as f64 - 20.0);
                values.push((1.0 - x.hypot(y) / 10.0).max(0.0));
            }
        }
        MagnitudeGrid {
            lon0: -20.0,
            lat0: -20.0,
            step,
            nx,
            ny,
            values,
        }
    }

    #[test]
    fn contours_of_a_cone_are_circles() {
        let segs = contour_segments(&cone(), 0.5);
        assert!(segs.len() > 20);
        for s in segs {
            for p in s {
                let r = p[0].hypot(p[1]);
                assert!((r - 5.0).abs() < 0.2, "point at radius {r}");
            }
        }
    }

    #[test]
    fn a_line_across_the_window_edge_does_not_jump_across_the_map() {
        let pr = Projection {
            lon_min: -170.0,
            lat_max: 85.0,
            scale: 2.0,
            cos0: 1.0,
            top: 0.0,
        };
        let d = polyline(&pr, [(-170.5, 70.0), (-169.5, 70.0)].into_iter());
        let xs: Vec<f64> = d
            .split(['M', 'L'])
            .filter(|p| !p.is_empty())
            .map(|p| p.split(',').next().and_then(|x| x.parse().ok()).unwrap_or(f64::NAN))
            .collect();
        // Two copies of a two-point line, each about 2 px long, one at each edge of the map.
        assert_eq!(xs.len(), 4);
        assert!((xs[1] - xs[0]).abs() < 3.0, "{d}");
        assert!((xs[3] - xs[2]).abs() < 3.0, "{d}");
        assert!(xs[0] > 700.0 && xs[2] < 2.0, "{d}");
    }

    #[test]
    fn land_asset_parses() {
        let rings = LAND.lines().filter(|l| !l.starts_with('#')).count();
        assert!(rings > 100);
    }

    #[test]
    fn escapes_xml() {
        assert_eq!(xml("a<b & \"c\""), "a&lt;b &amp; &quot;c&quot;");
    }
}
