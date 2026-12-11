//! GeoJSON (RFC 7946) export of a path of totality or annularity.
//!
//! Lines that cross the antimeridian are split there, as RFC 7946 §3.1.9
//! recommends, so that ordinary GIS tools and web maps draw them correctly.

use crate::path::{Greatest, LatLon, PathPoint};
use serde_json::{Value, json};

/// Splits a polyline wherever consecutive points jump more than 180° in
/// longitude, inserting interpolated points on ±180°.
pub fn split_antimeridian(points: &[LatLon]) -> Vec<Vec<[f64; 2]>> {
    let mut parts: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut cur: Vec<[f64; 2]> = Vec::new();
    for (i, p) in points.iter().enumerate() {
        if i > 0 {
            let q = points[i - 1];
            let jump = p.lon - q.lon;
            if jump.abs() > 180.0 {
                // Unwrap p next to q, find where the segment meets ±180.
                let p_lon = if jump > 0.0 { p.lon - 360.0 } else { p.lon + 360.0 };
                let edge = if jump > 0.0 { -180.0 } else { 180.0 };
                let f = (edge - q.lon) / (p_lon - q.lon);
                let lat = q.lat + f * (p.lat - q.lat);
                cur.push([edge, lat]);
                parts.push(std::mem::take(&mut cur));
                cur.push([-edge, lat]);
            }
        }
        cur.push([p.lon, p.lat]);
    }
    if !cur.is_empty() {
        parts.push(cur);
    }
    parts.retain(|p| p.len() >= 2);
    parts
}

fn line_feature(name: &str, pts: &[LatLon]) -> Option<Value> {
    let parts = split_antimeridian(pts);
    if parts.is_empty() {
        return None;
    }
    Some(json!({
        "type": "Feature",
        "properties": { "name": name },
        "geometry": { "type": "MultiLineString", "coordinates": parts }
    }))
}

/// Builds a FeatureCollection with the central line, the two limits and
/// the point of greatest eclipse.
pub fn path_collection(title: &str, greatest: &Greatest, rows: &[PathPoint]) -> Value {
    let central: Vec<LatLon> = rows.iter().map(|r| r.central).collect();
    let north: Vec<LatLon> = rows.iter().filter_map(|r| r.north).collect();
    let south: Vec<LatLon> = rows.iter().filter_map(|r| r.south).collect();
    let mut features: Vec<Value> = [
        ("central line", &central),
        ("northern limit", &north),
        ("southern limit", &south),
    ]
    .into_iter()
    .filter_map(|(n, p)| line_feature(n, p))
    .collect();
    if let Some(p) = greatest.place {
        features.push(json!({
            "type": "Feature",
            "properties": {
                "name": "greatest eclipse",
                "ut": greatest.ut,
                "kind": greatest.kind,
                "gamma": greatest.gamma,
                "magnitude": greatest.magnitude,
                "duration_s": greatest.duration_s,
                "width_km": greatest.width_km,
            },
            "geometry": { "type": "Point", "coordinates": [p.lon, p.lat] }
        }));
    }
    json!({ "type": "FeatureCollection", "name": title, "features": features })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splits_at_antimeridian() {
        let pts = [
            LatLon { lat: 0.0, lon: 170.0 },
            LatLon { lat: 2.0, lon: 179.0 },
            LatLon { lat: 4.0, lon: -171.0 },
        ];
        let parts = split_antimeridian(&pts);
        assert_eq!(parts.len(), 2);
        let end = parts[0].last().copied().unwrap_or_default();
        assert_eq!(end[0], 180.0);
        assert!((end[1] - 2.2).abs() < 1e-9); // 1/10 of the way from 2 to 4
        assert_eq!(parts[1][0], [-180.0, end[1]]);
    }

    #[test]
    fn plain_line_is_one_part() {
        let pts = [LatLon { lat: 0.0, lon: -10.0 }, LatLon { lat: 1.0, lon: 10.0 }];
        assert_eq!(split_antimeridian(&pts).len(), 1);
    }
}
