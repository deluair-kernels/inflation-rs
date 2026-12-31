//! Log-linear gross growth or discount factors, anchored at one.
use crate::{Result, finite, option::Model, positive};
#[derive(Clone, Debug)]
pub struct Curve(Vec<(f64, f64)>);
impl Curve {
    pub fn factors(nodes: &[(f64, f64)]) -> Result<Self> {
        let mut v = vec![(0., 0.)];
        for &(t, x) in nodes {
            if finite(t)? <= v.last().unwrap().0 {
                return Err("unordered maturities");
            }
            v.push((t, positive(x)?.ln()))
        }
        if v.len() < 2 {
            return Err("empty curve");
        }
        Ok(Self(v))
    }
    pub fn zciis(quotes: &[(f64, f64)]) -> Result<Self> {
        let nodes = quotes
            .iter()
            .map(|&(t, k)| (t, (t * k.ln_1p()).exp()))
            .collect::<Vec<_>>();
        Self::factors(&nodes)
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
        Self::factors(
            &times
                .iter()
                .map(|&t| Ok((t, real.at(t)? / nominal.at(t)?)))
                .collect::<Result<Vec<_>>>()?,
        )
    }
    /// Annual spot-start swaps. A common CPI growth factor per quote interval.
    pub fn yoyis(
        quotes: &[(usize, f64)],
        discount: &Self,
        model: Option<&dyn Model>,
    ) -> Result<Self> {
        let (mut last, mut pv, mut annuity, mut growth) = (0, 0., 0., 1.);
        let mut nodes = Vec::new();
        for &(year, k) in quotes {
            if year <= last || year > 10000 {
                return Err("invalid YoY tenor");
            }
            let (mut weight, mut segment) = (0., 0.);
            for i in last + 1..=year {
                let t = i as f64;
                let df = discount.at(t)?;
                weight += df * correction(model, t)?;
                segment += df;
            }
            annuity += segment;
            let target = finite(k * annuity)?;
            let g = positive((target - pv + segment) / weight)?;
            growth *= g.powi((year - last) as i32);
            nodes.push((year as f64, growth));
            pv = target;
            last = year;
        }
        Self::factors(&nodes)
    }
    pub fn yoy_par(&self, year: usize, discount: &Self, model: Option<&dyn Model>) -> Result<f64> {
        if year == 0 || year > 10000 {
            return Err("invalid YoY tenor");
        }
        let (mut pv, mut a) = (0., 0.);
        for i in 1..=year {
            let t = i as f64;
            let df = discount.at(t)?;
            a += df;
            pv += df * (self.forward(t - 1., t)? * correction(model, t)? - 1.);
        }
        finite(pv / a)
    }
    /// Receive inflation, pay annual compounded fixed rate.
    pub fn zc_pv(&self, t: f64, k: f64, face: f64, discount: &Self) -> Result<f64> {
        finite(
            positive(face)?
                * discount.at(t)?
                * (self.at(positive(t)?)? - positive(1. + k)?.powf(t)),
        )
    }
    pub fn yoy_pv(
        &self,
        year: usize,
        k: f64,
        face: f64,
        discount: &Self,
        model: Option<&dyn Model>,
    ) -> Result<f64> {
        let spread = self.yoy_par(year, discount, model)? - k;
        let mut a = 0.;
        for i in 1..=year {
            a += discount.at(i as f64)?
        }
        finite(positive(face)? * spread * a)
    }
}
fn correction(model: Option<&dyn Model>, t: f64) -> Result<f64> {
    match model {
        None => Ok(1.),
        Some(m) => Ok(m.moments(t - 1., t, t)?.0),
    }
}
