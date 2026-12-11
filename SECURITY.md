# Security policy

Umbra reads binary ephemeris files, so a malformed file is the main input worth worrying about. The reader is written in safe Rust (`unsafe_code = "forbid"`) and checks every offset and count against the file length; a bad file should produce an error, never a crash or an out-of-bounds read. `tests/robustness.rs` truncates and randomly corrupts the bundled ephemeris thousands of times to check that.

## Reporting a problem

If you find an input that makes Umbra panic, hang or read out of bounds, please report it privately through GitHub's **Report a vulnerability** form on this repository's Security tab, rather than in a public issue. Include the file (or how to make it) and the command you ran.

Only the latest version on `main` is supported.
