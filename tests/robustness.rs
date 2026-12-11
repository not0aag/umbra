//! Damaged ephemeris files must give errors, not panics.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use umbra::ephemeris::Ephemeris;
use umbra::spk::Spk;
use umbra::time::{Tt, Ut};

const FIXTURE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/de421-2017-2030.bsp");

/// Opens the bytes and, if that works, evaluates the Sun and Moon once.
/// Any `Err` is fine; a panic fails the test.
fn exercise(bytes: &[u8]) {
    let Ok(spk) = Spk::from_bytes(bytes) else { return };
    let Ok(eph) = Ephemeris::new(spk) else { return };
    let tt = Tt(Ut::parse("2024-04-08T18:00Z").unwrap().0);
    let _ = eph.sun_moon(tt, tt.to_ut(70.0));
    let _ = eph.sun_moon_apparent(tt, tt.to_ut(70.0));
}

#[test]
fn truncated_files_are_rejected() {
    let bytes = std::fs::read(FIXTURE).unwrap();
    let mut len = 0;
    while len < bytes.len() {
        exercise(&bytes[..len]);
        len = len * 2 + 97;
    }
}

#[test]
fn corrupted_headers_and_directories_are_rejected() {
    let bytes = std::fs::read(FIXTURE).unwrap();
    // A small deterministic generator, so failures reproduce.
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..2000 {
        let mut b = bytes.clone();
        // The first records hold the file record, summaries and names.
        for _ in 0..1 + next() % 4 {
            let i = (next() % 4096) as usize;
            b[i] = next() as u8;
        }
        exercise(&b);
    }
    for _ in 0..500 {
        // Anywhere in the file, including segment directories and data.
        let mut b = bytes.clone();
        let i = (next() % b.len() as u64) as usize;
        b[i] = next() as u8;
        exercise(&b);
    }
}
