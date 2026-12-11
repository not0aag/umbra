# 1. Parse SPK files directly

## Status

Accepted.

## Context

JPL distributes its planetary ephemerides as SPK files in NASA's DAF binary container. The usual way to read them is the CSPICE toolkit (C, with FFI bindings) or a Rust crate built on a large astrodynamics stack. Umbra needs one segment type (type 2, Chebyshev position), five bodies and nothing else.

## Decision

Write a small DAF/SPK reader: file record, summary records, segment directories, type-2 records, Clenshaw evaluation of position and its derivative. Check every offset and count against the file length, reject non-finite directory values, and read both byte orders that DAF allows (`LTL-IEEE`, `BIG-IEEE`).

## Consequences

- No C toolchain, no FFI, no `unsafe`; the reader is about 450 lines including tests.
- Only type-2 segments are supported. DE4xx planetary files use them; other kernels (types 3, 13, 21 and so on) would need new code. Other segment types are skipped, and a file with no type-2 segment, or one that lacks a body Umbra needs, is rejected with a message.
- The same code writes trimmed files (`umbra trim`), which made the 1 MB fixture possible (ADR 6).
- Correctness rests on our tests: the cross-check with Skyfield agrees to 2 mas over 1900–2050.
