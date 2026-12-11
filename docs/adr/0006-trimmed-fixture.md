# 6. Commit a trimmed ephemeris as the test fixture

## Status

Accepted.

## Context

The validation tests need a real JPL ephemeris. DE421 is 16 MB; downloading it in CI adds a network dependency and a third-party host to every run, and a cached copy still has to come from somewhere.

## Decision

Commit a 1 MB slice of DE421 covering 2017–2030, made with `umbra trim`, with its source hash, command and result hash in `tests/data/README.md`.

## Consequences

- Tests run offline and in about a second.
- The slice is checked to give byte-identical `list --json` output to the full file over its range.
- Validation is limited to eclipses in 2017–2030 (the frame cross-check covers 1900–2050 separately).
- The fixture ships with the source, so anyone can reproduce every number in VALIDATION.md.
