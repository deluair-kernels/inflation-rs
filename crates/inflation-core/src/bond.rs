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
    fn moments(self, market: &Inputs, pay: f64, shift: f64) -> Result<(f64, f64, f64)> {
        match self {
            Self::Known(x) => Ok((positive(x)?, 0., 0.)),
            Self::Projected { time, scale } => {
                let (adj, v) = market.model.moments(0., time, pay)?;
                Ok((
                    positive(scale * market.growth.at(time)? * adj * (shift * time).exp())?,
                    v,
                    time,
                ))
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
    fn moments(&self, m: &Inputs, shift: f64, floor: bool) -> Result<(f64, f64)> {
        let w = self.weight;
        if !(0. ..=1.).contains(&w) {
            return Err("invalid interpolation weight");
        }
        if w == 1. {
            let (x, v, _) = self.right.moments(m, self.pay, shift)?;
            return Ok((x, v));
        }
        let (x, u, s) = self.left.moments(m, self.pay, shift)?;
        if w == 0. {
            return Ok((x, u));
        }
        let (y, v, t) = self.right.moments(m, self.pay, shift)?;
        if t < s {
            return Err("reversed fixing times");
        }
        let a = (1. - w) * x;
        let b = w * y;
        let f = positive(a + b)?;
        if !floor {
            return Ok((f, 0.));
        }
        let cov = if s == 0. {
            0.
        } else {
            (u + v - m.model.moments(s, t, self.pay)?.1) / 2.
        };
        let r = a / f;
        let q = b / f;
        let variance = r * r * u.exp_m1() + q * q * v.exp_m1() + 2. * r * q * cov.exp_m1();
        Ok((f, finite(variance.ln_1p())?.max(0.)))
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
        self.shifted(m, 0., 0.)
    }
    fn shifted(&self, m: &Inputs, ie: f64, real: f64) -> Result<Price> {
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
            let df = positive(m.nominal.at(last)? * (-real * last).exp())?;
            let (f, v) = p.moments(m, ie, protected)?;
            dirty += df
                * self.face
                * f
                * (self.coupon * p.coupon_fraction + if principal { 1. } else { 0. });
            if protected {
                let total = match m.smile {
                    Some(slice) if v > 0. => slice.variance(f, 1.)?,
                    _ => v,
                };
                floor = df * self.face * black(Side::Floor, f, 1., total)?;
                dirty += floor;
            }
        }
        Ok(Price {
            dirty: finite(dirty)?,
            clean: finite(dirty - self.accrued)?,
            principal_floor: floor,
        })
    }
    /// Central cash changes per bp. Inflation up at fixed nominal, real down at fixed inflation.
    pub fn risk(&self, m: &Inputs) -> Result<Risk> {
        let h = 0.0001;
        Ok(Risk {
            ie01: (self.shifted(m, h, 0.)?.dirty - self.shifted(m, -h, 0.)?.dirty) / 2.,
            real_dv01: (self.shifted(m, 0., -h)?.dirty - self.shifted(m, 0., h)?.dirty) / 2.,
        })
    }
}
