//! Small, dependency-free 1-D root finding and minimisation.
//!
//! Both routines are bracketed: they cannot wander off to a different
//! contact or a different eclipse, which matters more here than speed.

use crate::Error;

/// Finds a root of `f` in `[a, b]` where `f(a)` and `f(b)` differ in sign,
/// using Brent's method (inverse quadratic interpolation with bisection
/// fallback). Converges to `tol` in `x`.
///
/// ```
/// let r = umbra::roots::brent_root(|x| x * x - 2.0, 0.0, 2.0, 1e-12)?;
/// assert!((r - 2f64.sqrt()).abs() < 1e-12);
/// # Ok::<(), umbra::Error>(())
/// ```
///
/// # Errors
/// [`Error::Numerical`] if the bracket is invalid or iteration fails.
pub fn brent_root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, tol: f64) -> Result<f64, Error> {
    let (mut fa, mut fb) = (f(a), f(b));
    if !(fa.is_finite() && fb.is_finite()) || fa * fb > 0.0 {
        return Err(Error::Numerical(format!("root not bracketed in [{a}, {b}]")));
    }
    if fa == 0.0 {
        return Ok(a);
    }
    if fb == 0.0 {
        return Ok(b);
    }
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for _ in 0..200 {
        if fb * fc > 0.0 {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * f64::EPSILON * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 {
            return Ok(b);
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            if 2.0 * p < (3.0 * xm * q - (tol1 * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += if d.abs() > tol1 { d } else { tol1.copysign(xm) };
        fb = f(b);
        if !fb.is_finite() {
            return Err(Error::Numerical("function returned a non-finite value".into()));
        }
    }
    Err(Error::Numerical("Brent root search did not converge".into()))
}

/// Minimises `f` on `[a, b]` with Brent's method (golden section plus
/// parabolic interpolation). Returns `(x_min, f(x_min))`.
///
/// ```
/// let (x, fx) = umbra::roots::brent_min(|x| (x - 1.5).powi(2) + 3.0, 0.0, 4.0, 1e-10);
/// // A minimum is located to about √ε of its position, so compare loosely.
/// assert!((x - 1.5).abs() < 1e-6 && (fx - 3.0).abs() < 1e-12);
/// ```
pub fn brent_min(f: impl Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> (f64, f64) {
    const CGOLD: f64 = 0.381_966_011_250_105_1; // (3 − √5) / 2
    let (mut a, mut b) = (a.min(b), a.max(b));
    let mut x = a + CGOLD * (b - a);
    let (mut w, mut v) = (x, x);
    let mut fx = f(x);
    let (mut fw, mut fv) = (fx, fx);
    let (mut d, mut e) = (0.0f64, 0.0f64);
    for _ in 0..200 {
        let xm = 0.5 * (a + b);
        let tol1 = tol * x.abs() + 1e-12;
        let tol2 = 2.0 * tol1;
        if (x - xm).abs() <= tol2 - 0.5 * (b - a) {
            break;
        }
        let mut golden = true;
        if e.abs() > tol1 {
            let r = (x - w) * (fx - fv);
            let mut q = (x - v) * (fx - fw);
            let mut p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            let etemp = e;
            e = d;
            if !(p.abs() >= (0.5 * q * etemp).abs() || p <= q * (a - x) || p >= q * (b - x)) {
                d = p / q;
                let u = x + d;
                if u - a < tol2 || b - u < tol2 {
                    d = tol1.copysign(xm - x);
                }
                golden = false;
            }
        }
        if golden {
            e = if x >= xm { a - x } else { b - x };
            d = CGOLD * e;
        }
        let u = if d.abs() >= tol1 { x + d } else { x + tol1.copysign(d) };
        let fu = f(u);
        if fu <= fx {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    (x, fx)
}

/// Scans `[a, b]` in `n` steps and returns every sub-interval where `f`
/// changes sign. Roots closer together than the step can be missed; callers
/// choose `n` from the physics (contacts are minutes apart, steps are ~1 min).
pub fn sign_changes(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let h = (b - a) / n as f64;
    let mut x0 = a;
    let mut f0 = f(a);
    for i in 1..=n {
        let x1 = a + h * i as f64;
        let f1 = f(x1);
        if f0.is_finite() && f1.is_finite() && (f0 == 0.0 || f0 * f1 < 0.0) {
            out.push((x0, x1));
        }
        x0 = x1;
        f0 = f1;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn root_rejects_unbracketed() {
        assert!(brent_root(|x| x * x + 1.0, -1.0, 1.0, 1e-9).is_err());
        assert!(brent_root(|_| f64::NAN, -1.0, 1.0, 1e-9).is_err());
    }

    #[test]
    fn root_finds_transcendental() {
        let r = brent_root(|x| x.cos() - x, 0.0, 1.0, 1e-14).unwrap();
        assert!((r - 0.739_085_133_215_160_6).abs() < 1e-12);
    }

    #[test]
    fn min_on_boundary_and_interior() {
        let (x, _) = brent_min(|x| x, 0.0, 1.0, 1e-9);
        assert!(x < 1e-6);
        let (x, _) = brent_min(|x| (x - 0.3).abs(), -2.0, 2.0, 1e-10);
        assert!((x - 0.3).abs() < 1e-7);
    }

    #[test]
    fn sign_changes_counts() {
        let v = sign_changes(f64::sin, 0.5, 10.0, 100);
        assert_eq!(v.len(), 3); // π, 2π, 3π
    }
}
