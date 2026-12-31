//! Log-linear gross growth or discount factors, anchored at one.
use crate::{
    Result, finite,
    option::{Model, RatioOption, Side},
    positive,
};
#[derive(Clone, Debug)]
pub struct Curve(Vec<(f64, f64)>);
impl Curve {
    fn logs(nodes: impl IntoIterator<Item = Result<(f64, f64)>>) -> Result<Self> {
        let mut v = vec![(0., 0.)];
        for node in nodes {
            let (t, log) = node?;
            if finite(t)? <= v.last().unwrap().0 {
                return Err("unordered maturities");
            }
            positive(log.exp())?;
            v.push((t, log));
        }
        if v.len() == 1 {
            return Err("empty curve");
        }
        Ok(Self(v))
    }
    pub fn factors(nodes: &[(f64, f64)]) -> Result<Self> {
        Self::logs(nodes.iter().map(|&(t, x)| Ok((t, positive(x)?.ln()))))
    }
    /// Continuously compounded zero yields, in decimal units.
    pub fn discount(nodes: &[(f64, f64)]) -> Result<Self> {
        Self::logs(nodes.iter().map(|&(t, y)| Ok((t, -t * y))))
    }
    pub fn zciis(quotes: &[(f64, f64)]) -> Result<Self> {
        Self::logs(quotes.iter().map(|&(t, k)| Ok((t, t * k.ln_1p()))))
    }
    pub fn log_factor(&self, t: f64) -> Result<f64> {
        if finite(t)? < 0. || t > self.0.last().unwrap().0 {
            return Err("outside curve");
        }
        let i = self.0.partition_point(|x| x.0 < t).max(1);
        let (s, a) = self.0[i - 1];
        let (u, b) = self.0[i];
        Ok(if t == u {
            b
        } else {
            a + (b - a) * ((t - s) / (u - s))
        })
    }
    pub fn at(&self, t: f64) -> Result<f64> {
        positive(self.log_factor(t)?.exp())
    }
    pub fn annual(&self, t: f64) -> Result<f64> {
        finite((self.log_factor(t)? / positive(t)?).exp_m1())
    }
    pub fn forward(&self, s: f64, t: f64) -> Result<f64> {
        if t < s {
            return Err("reversed dates");
        }
        positive((self.log_factor(t)? - self.log_factor(s)?).exp())
    }
    pub fn breakeven(nominal: &Self, real: &Self, times: &[f64]) -> Result<Self> {
        Self::logs(
            times
                .iter()
                .map(|&t| Ok((t, real.log_factor(t)? - nominal.log_factor(t)?))),
        )
    }
    /// Annual spot-start swaps. A common CPI growth factor per quote interval.
    pub fn yoyis(
        quotes: &[(usize, f64)],
        discount: &Self,
        model: Option<&dyn Model>,
    ) -> Result<Self> {
        let (mut last, mut pv, mut annuity, mut growth) = (0, 0., 0., 0.);
        let mut nodes = Vec::new();
        for &(year, k) in quotes {
            if year <= last || year > 10000 {
                return Err("invalid YoY tenor");
            }
            let (mut weight, mut segment, mut convexity) = (0., 0., 0.);
            for i in last + 1..=year {
                let t = i as f64;
                let df = discount.at(t)?;
                let adj = correction(model, t)?;
                weight += df * adj;
                convexity += df * (adj - 1.);
                segment += df;
            }
            annuity += segment;
            let target = finite(k * annuity)?;
            let rate = (target - pv - convexity) / positive(weight)?;
            growth += finite(rate.ln_1p())? * (year - last) as f64;
            nodes.push((year as f64, growth));
            pv = target;
            last = year;
        }
        Self::logs(nodes.into_iter().map(Ok))
    }
    pub fn yoy_par(&self, year: usize, discount: &Self, model: Option<&dyn Model>) -> Result<f64> {
        let (pv, a) = self.yoy_legs(year, discount, model)?;
        finite(pv / a)
    }
    fn yoy_legs(
        &self,
        year: usize,
        discount: &Self,
        model: Option<&dyn Model>,
    ) -> Result<(f64, f64)> {
        if year == 0 || year > 10000 {
            return Err("invalid YoY tenor");
        }
        let (mut pv, mut a) = (0., 0.);
        for i in 1..=year {
            let t = i as f64;
            let df = discount.at(t)?;
            a += df;
            pv += df
                * (self.log_factor(t)? - self.log_factor(t - 1.)? + correction(model, t)?.ln())
                    .exp_m1();
        }
        Ok((finite(pv)?, positive(a)?))
    }
    /// Receive inflation, pay annual compounded fixed rate.
    pub fn zc_pv(&self, t: f64, k: f64, face: f64, discount: &Self) -> Result<f64> {
        let a = self.log_factor(positive(t)?)?;
        let b = finite(t * k.ln_1p())?;
        let spread = if a > b {
            -a.exp() * (b - a).exp_m1()
        } else {
            b.exp() * (a - b).exp_m1()
        };
        finite(positive(face)? * discount.at(t)? * spread)
    }
    /// Spot-start annual YoY cap or floor with unit accruals. Strike is a net rate.
    pub fn yoy_option(
        &self,
        year: usize,
        strike: f64,
        side: Side,
        face: f64,
        discount: &Self,
        model: &dyn Model,
    ) -> Result<f64> {
        if !(1..=10000).contains(&year) {
            return Err("invalid YoY tenor");
        }
        let gross = positive(1. + strike)?;
        let mut total = 0.;
        let mut previous = 0.;
        for i in 1..=year {
            let end = i as f64;
            let option = RatioOption {
                start: previous,
                end,
                payment: end,
                strike: gross,
                side,
                smile: None,
            };
            total += option.pv(self.forward(previous, end)?, discount.at(end)?, model)?;
            previous = end;
        }
        finite(positive(face)? * total)
    }
    pub fn yoy_pv(
        &self,
        year: usize,
        k: f64,
        face: f64,
        discount: &Self,
        model: Option<&dyn Model>,
    ) -> Result<f64> {
        let (pv, a) = self.yoy_legs(year, discount, model)?;
        finite(positive(face)? * (pv - k * a))
    }
}
fn correction(model: Option<&dyn Model>, t: f64) -> Result<f64> {
    match model {
        None => Ok(1.),
        Some(m) => positive(m.moments(t - 1., t, t)?.0),
    }
}
