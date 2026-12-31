//! Gaussian forward-index models and gross-ratio options.
use crate::{Result, finite, positive};
#[derive(Clone, Copy, Debug)]
pub struct Jy {
    pub mean_reversion: [f64; 2],
    pub sigma: [f64; 3],
    /// Nominal-real, nominal-index, real-index.
    pub rho: [f64; 3],
}
fn loading(a: f64, s: f64, x: f64) -> f64 {
    if a == 0. {
        s * x
    } else {
        -s * (-a * x).exp_m1() / a
    }
}
impl Jy {
    fn validate(&self) -> Result<()> {
        for &x in self.mean_reversion.iter().chain(&self.sigma) {
            if finite(x)? < 0. {
                return Err("negative model parameter");
            }
        }
        for x in self.rho {
            if finite(x)?.abs() > 1. {
                return Err("invalid correlation");
            }
        }
        let [a, b, c] = self.rho;
        if 1. + 2. * a * b * c - a * a - b * b - c * c < -1e-14 {
            return Err("indefinite correlation");
        }
        Ok(())
    }
}
impl Model for Jy {
    fn moments(&self, s: f64, t: f64, p: f64) -> Result<(f64, f64)> {
        self.validate()?;
        if finite(s)? < 0. || finite(t)? < s || finite(p)? < t {
            return Err("invalid option times");
        }
        let [an, ar] = self.mean_reversion;
        let [sn, sr, si] = self.sigma;
        let [nr, ni, ri] = self.rho;
        let (mut variance, mut drift) = (0., 0.);
        // Integrate on each side of the reset discontinuity separately.
        for (lo, hi, reset) in [(0., s, true), (s, t, false)] {
            if hi == lo {
                continue;
            }
            let n = (((hi - lo) * an.max(ar) / 3.).ceil() as usize).max(1);
            if n > 10000 {
                return Err("model outside integration range");
            }
            let h = (hi - lo) / (2. * n as f64);
            for j in 0..n {
                let mid = lo + (2 * j + 1) as f64 * h;
                for (x, w) in [
                    (0.1834346424956498, 0.362683783378362),
                    (0.525532409916329, 0.3137066458778873),
                    (0.7966664774136267, 0.2223810344533745),
                    (0.9602898564975363, 0.1012285362903763),
                ] {
                    for u in [mid - x * h, mid + x * h] {
                        let bn = loading(an, sn, t - u);
                        let br = loading(ar, sr, t - u);
                        let delay = (-an * (t - u)).exp() * loading(an, sn, p - t);
                        let (a, b, c) = if reset {
                            let ns = loading(an, sn, s - u);
                            let rs = loading(ar, sr, s - u);
                            let dn = (-an * (s - u)).exp() * loading(an, sn, t - s);
                            let dr = (-ar * (s - u)).exp() * loading(ar, sr, t - s);
                            drift += h * w * dr * (nr * ns - rs + ri * si);
                            (dn, -dr, 0.)
                        } else {
                            (bn, -br, si)
                        };
                        drift -= h * w * delay * (a + nr * b + ni * c);
                        variance += h
                            * w
                            * (a * a + b * b + c * c + 2. * (a * b * nr + a * c * ni + b * c * ri));
                    }
                }
            }
        }
        Ok((positive(drift.exp())?, finite(variance)?.max(0.)))
    }
}
#[derive(Clone, Copy, Debug)]
pub enum Side {
    Cap,
    Floor,
}
#[link(name = "m")]
unsafe extern "C" {
    fn erf(x: f64) -> f64;
    fn erfc(x: f64) -> f64;
}
fn normal(x: f64) -> f64 {
    // SAFETY: system libm erfc accepts any double and has no pointer arguments.
    unsafe { 0.5 * erfc(-x * std::f64::consts::FRAC_1_SQRT_2) }
}
/// Undiscounted unit payoff on gross growth, strike one for a par floor.
pub fn black(side: Side, f: f64, k: f64, v: f64) -> Result<f64> {
    positive(f)?;
    positive(k)?;
    if finite(v)? < 0. {
        return Err("negative variance");
    }
    let sign = match side {
        Side::Cap => 1.,
        Side::Floor => -1.,
    };
    if v == 0. {
        return Ok((sign * (f - k)).max(0.));
    }
    let z = v.sqrt();
    if f == k {
        // SAFETY: libm erf takes a single double.
        return finite(f * unsafe { erf(z * 0.5 * std::f64::consts::FRAC_1_SQRT_2) });
    }
    let log_fk = if (f - k).abs() < 0.5 * k {
        ((f - k) / k).ln_1p()
    } else {
        f.ln() - k.ln()
    };
    let d = log_fk / z + 0.5 * z;
    let otm = if f > k {
        k * normal(z - d) - f * normal(-d)
    } else {
        f * normal(d) - k * normal(d - z)
    };
    finite((sign * (f - k)).max(0.) + otm.max(0.))
}
/// One expiry slice of total Black variance by log strike/forward.
#[derive(Clone, Copy)]
pub struct Smile<'a>(pub &'a [(f64, f64)]);
impl Smile<'_> {
    pub fn variance(self, f: f64, k: f64) -> Result<f64> {
        let x = positive(k)?.ln() - positive(f)?.ln();
        let mut prev = f64::NEG_INFINITY;
        for &(m, v) in self.0 {
            if finite(m)? <= prev || finite(v)? < 0. {
                return Err("invalid smile");
            }
            prev = m;
        }
        let i = self.0.partition_point(|q| q.0 < x);
        if let Some(&(m, v)) = self.0.get(i)
            && m == x
        {
            return Ok(v);
        }
        if i == 0 || i == self.0.len() {
            return Err("outside smile");
        }
        let (a, u) = self.0[i - 1];
        let (b, v) = self.0[i];
        finite(u + (v - u) * ((x - a) / (b - a)))
    }
}
#[derive(Clone, Copy)]
pub struct RatioOption<'a> {
    pub start: f64,
    pub end: f64,
    pub payment: f64,
    pub strike: f64,
    pub side: Side,
    pub smile: Option<Smile<'a>>,
}
impl RatioOption<'_> {
    /// Input growth is the quotient of end and start CPI forwards.
    pub fn pv(&self, growth: f64, df: f64, model: &dyn Model) -> Result<f64> {
        let (adj, var) = model.moments(self.start, self.end, self.payment)?;
        let f = growth * adj;
        let v = match self.smile {
            Some(slice) if self.start < self.end => slice.variance(f, self.strike)?,
            _ => var,
        };
        finite(positive(df)? * black(self.side, f, self.strike, v)?)
    }
}

pub trait Model {
    /// Payment-measure multiplier on F(t)/F(s), and log variance of I(t)/I(s).
    fn moments(&self, s: f64, t: f64, p: f64) -> Result<(f64, f64)>;
}

/// Forward CPI market model with common index driver and Ho-Lee nominal rates.
/// Each pair is (inclusive residual maturity limit, annual forward volatility).
pub struct ForwardMarket<'a> {
    pub buckets: &'a [(f64, f64)],
    pub nominal_sigma: f64,
    pub correlation: f64,
}
impl Model for ForwardMarket<'_> {
    fn moments(&self, s: f64, t: f64, p: f64) -> Result<(f64, f64)> {
        if finite(s)? < 0. || finite(t)? < s || finite(p)? < t {
            return Err("invalid option times");
        }
        if finite(self.nominal_sigma)? < 0. || finite(self.correlation)?.abs() > 1. {
            return Err("invalid nominal parameters");
        }
        let mut prev = 0.;
        for &(limit, sigma) in self.buckets {
            if finite(limit)? <= prev || finite(sigma)? < 0. {
                return Err("invalid volatility buckets");
            }
            prev = limit;
        }
        if prev < t {
            return Err("volatility curve too short");
        }
        let (mut var, mut drift) = (0., 0.);
        let rate = self.nominal_sigma * self.correlation;
        // Integrate backwards in calendar time, splitting at either bucket boundary.
        let mut u = t;
        while u > 0. {
            let load = |expiry: f64| {
                let i = self
                    .buckets
                    .partition_point(|&(limit, _)| expiry - limit >= u);
                let next = if i + 1 == self.buckets.len() {
                    0.
                } else {
                    expiry - self.buckets[i].0
                };
                (self.buckets[i].1, next)
            };
            let (b, end) = load(t);
            let (a, start) = if u > s { (0., s) } else { load(s) };
            let next = end.max(start).max(0.);
            let dt = u - next;
            var += dt * (b - a).powi(2);
            drift += dt * (a * (a - b) + rate * ((p - s) * a - (p - t) * b));
            u = next;
        }
        Ok((positive(drift.exp())?, finite(var)?))
    }
}

/// Precomputed local normal CDF expansions for repeated unit-strike floor grids.
pub struct FloorGrid {
    pieces: [[f64; 8]; 512],
}
impl Default for FloorGrid {
    fn default() -> Self {
        let pieces = std::array::from_fn(|i| {
            let x = -((i as f64) + 0.5) / 32.;
            let mut c = [0.; 8];
            c[0] = normal(x);
            c[1] = (-0.5 * x * x).exp() / (2. * std::f64::consts::PI).sqrt();
            // Differentiate phi'(x) = -x phi(x), including Taylor factorials.
            for n in 2..8 {
                c[n] = (-x * c[n - 1] - (n - 2) as f64 * c[n - 2] / (n - 1) as f64) / n as f64;
            }
            c
        });
        Self { pieces }
    }
}
impl FloorGrid {
    #[inline(always)]
    fn cdf(&self, x: f64) -> f64 {
        let i = (x.abs() * 32.) as u32;
        if i >= 512 {
            return normal(x);
        }
        let c = &self.pieces[i as usize];
        let h = (i as f64 + 0.5) / 32. - x.abs();
        let q = h * h;
        let a = q.mul_add(h.mul_add(c[3], c[2]), h.mul_add(c[1], c[0]));
        let b = q.mul_add(h.mul_add(c[7], c[6]), h.mul_add(c[5], c[4]));
        let y = (q * q).mul_add(b, a);
        if x > 0. { 1. - y } else { y }
    }
    /// Sum across the Cartesian product. Scratch holds one log per forward.
    pub fn sum(&self, forwards: &[f64], variances: &[f64], scratch: &mut [f64]) -> Result<f64> {
        if scratch.len() != forwards.len() {
            return Err("wrong scratch size");
        }
        for (&f, l) in forwards.iter().zip(scratch.iter_mut()) {
            *l = positive(f)?.ln()
        }
        let mut sum = 0.;
        for &v in variances {
            if v == 0. {
                sum += forwards.iter().map(|&f| (1. - f).max(0.)).sum::<f64>();
                continue;
            }
            let z = positive(v)?.sqrt();
            let inv = -1. / z;
            for (&f, &l) in forwards.iter().zip(scratch.iter()) {
                let d = l * inv - 0.5 * z;
                sum += (self.cdf(d + z) - f * self.cdf(d)).max(0.);
            }
        }
        finite(sum)
    }
}

/// Spot-start, unit principal puts across dated curves. One output strip per
/// annual volatility. Precompute invariant transforms before repeated shocks.
pub struct FloorBook {
    f: Vec<f64>,
    log_scaled: Vec<f64>,
    root: Vec<f64>,
    df: Vec<f64>,
    grid: FloorGrid,
}

impl FloorBook {
    /// Each input is (gross forward, years to fixing, payment discount).
    pub fn new(nodes: impl IntoIterator<Item = (f64, f64, f64)>) -> Result<Self> {
        let mut book = Self {
            f: vec![],
            log_scaled: vec![],
            root: vec![],
            df: vec![],
            grid: FloorGrid::default(),
        };
        for (f, t, d) in nodes {
            let r = positive(t)?.sqrt();
            book.log_scaled.push(finite(positive(f)?.ln() / r)?);
            book.f.push(f);
            book.root.push(r);
            book.df.push(positive(d)?);
        }
        if book.f.is_empty() {
            return Err("empty floor book");
        }
        Ok(book)
    }
    pub fn price(&self, sigmas: &[f64], out: &mut [f64], workers: usize) -> Result<()> {
        let n = self.f.len();
        if workers == 0 || sigmas.is_empty() || n.checked_mul(sigmas.len()) != Some(out.len()) {
            return Err("invalid floor dimensions");
        }
        for &s in sigmas {
            if finite(s)? < 0. {
                return Err("negative volatility");
            }
        }
        if workers == 1 || sigmas.len() == 1 {
            self.block(sigmas, out);
        } else {
            let per = sigmas.len().div_ceil(workers);
            std::thread::scope(|scope| {
                for (vols, prices) in sigmas.chunks(per).zip(out.chunks_mut(per * n)) {
                    scope.spawn(move || self.block(vols, prices));
                }
            });
        }
        Ok(())
    }
    fn block(&self, sigmas: &[f64], out: &mut [f64]) {
        let n = self.f.len();
        for start in (0..n).step_by(1024) {
            let end = n.min(start + 1024);
            for (&s, row) in sigmas.iter().zip(out.chunks_exact_mut(n)) {
                let inv = -1. / s;
                let prices = &mut row[start..end];
                let forwards = &self.f[start..end];
                let logs = &self.log_scaled[start..end];
                let roots = &self.root[start..end];
                let discounts = &self.df[start..end];
                for i in 0..prices.len() {
                    let f = forwards[i];
                    let z = s * roots[i];
                    let put = if z == 0. || !inv.is_finite() {
                        (1. - f).max(0.)
                    } else if !z.is_finite() {
                        1.
                    } else {
                        let d = logs[i].mul_add(inv, -z * 0.5);
                        (-f).mul_add(self.grid.cdf(d), self.grid.cdf(d + z)).max(0.)
                    };
                    prices[i] = discounts[i] * put;
                }
            }
        }
    }
}
