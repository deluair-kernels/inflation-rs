//! Settlement-date cash-flow valuation. Times are measured from settlement.
use crate::{
    Result,
    curve::Curve,
    finite,
    index::{Market, days},
    option::{Model, Side, Smile, black},
    positive,
};
#[derive(Clone, Copy)]
pub enum Fixing {
    /// Already published level divided by original base.
    Known(f64),
    /// Spot/base times any seasonal multiplier, before curve growth.
    Projected { time: f64, scale: f64 },
}
impl Fixing {
    fn moments(self, market: &Inputs, pay: f64) -> Result<(f64, f64, f64)> {
        match self {
            Self::Known(x) => Ok((positive(x)?, 0., 0.)),
            Self::Projected { time, scale } => {
                let (adj, v) = market.model.moments(0., time, pay)?;
                Ok((positive(scale * market.growth.at(time)? * adj)?, v, time))
            }
        }
    }
}
#[derive(Clone, Copy)]
pub struct Payment {
    pub pay: f64,
    pub coupon_fraction: f64,
    pub left: Fixing,
    pub right: Fixing,
    pub weight: f64,
}
impl Payment {
    /// Supply M-3 and M-2 observations for the unadjusted reference date.
    pub fn regular(
        market: Market,
        pay: f64,
        id: u32,
        day: u32,
        left: Fixing,
        right: Fixing,
    ) -> Result<Self> {
        if !(3..9999 * 12).contains(&id) || day == 0 || day > days(id) {
            return Err("invalid reference date");
        }
        Ok(Self {
            pay,
            coupon_fraction: 1. / market.frequency() as f64,
            left,
            right,
            weight: (day - 1) as f64 / days(id) as f64,
        })
    }
    fn prepare(&self, m: &Inputs, protected: bool) -> Result<Reference> {
        let w = self.weight;
        if !(0. ..=1.).contains(&w) {
            return Err("invalid interpolation weight");
        }
        let (x, u, s) = if w == 1. {
            (0., 0., 0.)
        } else {
            self.left.moments(m, self.pay)?
        };
        let (y, v, t) = if w == 0. {
            (0., 0., s)
        } else {
            self.right.moments(m, self.pay)?
        };
        if t < s {
            return Err("reversed fixing times");
        }
        let cov = if protected && s > 0. && w > 0. {
            (u + v - m.model.moments(s, t, self.pay)?.1) / 2.
        } else {
            0.
        };
        Ok(Reference {
            left: (1. - w) * x,
            right: w * y,
            s,
            t,
            u,
            v,
            cov,
        })
    }
}
struct Reference {
    left: f64,
    right: f64,
    s: f64,
    t: f64,
    u: f64,
    v: f64,
    cov: f64,
}
impl Reference {
    fn value(&self, shift: f64, protected: bool, smile: Option<Smile>) -> Result<(f64, f64)> {
        let a = self.left * (shift * self.s).exp();
        let b = self.right * (shift * self.t).exp();
        let f = positive(a + b)?;
        if !protected || (self.u == 0. && a >= 1.) || (self.v == 0. && b >= 1.) {
            return Ok((f, 0.));
        }
        let put = if self.u == 0. && self.v == 0. {
            (1. - f).max(0.)
        } else if let Some(slice) = smile {
            black(Side::Floor, f, 1., slice.variance(f, 1.)?)?
        } else if self.u == 0. || self.v == 0. {
            // Strip the deterministic amount from the strike before pricing.
            let (known, random, var) = if self.u == 0. {
                (a, b, self.v)
            } else {
                (b, a, self.u)
            };
            black(Side::Floor, random, 1. - known, var)?
        } else {
            let r = a / f;
            let q = b / f;
            let variance =
                r * r * self.u.exp_m1() + q * q * self.v.exp_m1() + 2. * r * q * self.cov.exp_m1();
            black(Side::Floor, f, 1., finite(variance.ln_1p())?.max(0.))?
        };
        Ok((f, put))
    }
}
pub struct Inputs<'a> {
    pub nominal: &'a Curve,
    pub growth: &'a Curve,
    pub model: &'a dyn Model,
    pub smile: Option<Smile<'a>>,
}
pub struct Bond<'a> {
    pub market: Market,
    pub face: f64,
    pub coupon: f64,
    /// Signed, indexed accrued cash. Exclude detached coupons from the schedule.
    pub accrued: f64,
    pub payments: &'a [Payment],
}
#[derive(Debug)]
pub struct Price {
    pub dirty: f64,
    pub clean: f64,
    pub principal_floor: f64,
}
#[derive(Debug)]
pub struct Risk {
    pub ie01: f64,
    pub real_dv01: f64,
}
impl Bond<'_> {
    pub fn price(&self, m: &Inputs) -> Result<Price> {
        Ok(self.evaluate(m, false)?.0)
    }
    /// Central cash changes per bp. Inflation up at fixed nominal, real down at fixed inflation.
    pub fn risk(&self, m: &Inputs) -> Result<Risk> {
        Ok(self.price_and_risk(m)?.1)
    }
    pub fn price_and_risk(&self, m: &Inputs) -> Result<(Price, Risk)> {
        self.evaluate(m, true)
    }
    fn evaluate(&self, m: &Inputs, risk: bool) -> Result<(Price, Risk)> {
        let h = 0.0001;
        let (mut ie01, mut real_dv01) = (0., 0.);
        positive(self.face)?;
        if self.payments.is_empty() || finite(self.coupon)? < 0. {
            return Err("invalid bond");
        }
        let (mut last, mut dirty, mut floor) = (0., 0., 0.);
        for (i, p) in self.payments.iter().enumerate() {
            if finite(p.pay)? <= last || finite(p.coupon_fraction)? < 0. {
                return Err("invalid cash flow");
            }
            last = p.pay;
            let principal = i + 1 == self.payments.len();
            let protected = principal && self.market.floored();
            let amount = positive(m.nominal.at(last)? * self.face)?;
            let units = self.coupon * p.coupon_fraction + if principal { 1. } else { 0. };
            let reference = p.prepare(m, protected)?;
            let flow = |shift| -> Result<(f64, f64)> {
                let (f, put) = reference.value(shift, protected, m.smile)?;
                Ok((finite(amount * (units * f + put))?, amount * put))
            };
            let (pv, put) = flow(0.)?;
            dirty += pv;
            floor += put;
            if risk {
                ie01 += (flow(h)?.0 - flow(-h)?.0) / 2.;
                real_dv01 += pv * (h * last).sinh();
            }
        }
        Ok((
            Price {
                dirty: finite(dirty)?,
                clean: finite(dirty - self.accrued)?,
                principal_floor: floor,
            },
            Risk {
                ie01: finite(ie01)?,
                real_dv01: finite(real_dv01)?,
            },
        ))
    }
}
