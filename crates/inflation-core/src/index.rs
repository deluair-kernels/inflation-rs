//! Month identifiers count from January of year 1 (zero).
use crate::{Result, positive};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Market {
    Tips,
    OatEi,
    Linker,
}
impl Market {
    pub fn frequency(self) -> usize {
        if self == Self::OatEi { 1 } else { 2 }
    }
    pub fn floored(self) -> bool {
        self != Self::Linker
    }
}
pub fn month(year: u32, m: u32) -> Result<u32> {
    if !(1..=9999).contains(&year) || !(1..=12).contains(&m) {
        return Err("invalid year or month");
    }
    Ok((year - 1) * 12 + m - 1)
}
pub fn days(id: u32) -> u32 {
    let y = id / 12 + 1;
    match id % 12 {
        1 => {
            28 + u32::from(y.is_multiple_of(4) && (!y.is_multiple_of(100) || y.is_multiple_of(400)))
        }
        3 | 5 | 8 | 10 => 30,
        _ => 31,
    }
}
/// Integer levels and ratios in units of 0.00001. Half-up at both stages.
pub struct Daily {
    left: u64,
    right: u64,
    n: u64,
    base: u64,
}
impl Daily {
    pub fn new(reference_month: u32, left: u32, right: u32, base: u32) -> Result<Self> {
        if left == 0 || right == 0 || base == 0 || reference_month >= 9999 * 12 {
            return Err("invalid month or fixing");
        }
        Ok(Self {
            left: left.into(),
            right: right.into(),
            n: days(reference_month).into(),
            base: base.into(),
        })
    }
    #[inline]
    fn point(&self, i: u64) -> (u64, u64) {
        let level = ((self.n - i) * self.left + i * self.right + self.n / 2) / self.n;
        (level, (level * 100000 + self.base / 2) / self.base)
    }
    pub fn fill(&self, out: &mut [u64]) -> Result<()> {
        if out.len() != self.n as usize {
            return Err("wrong daily buffer length");
        }
        for (i, x) in out.iter_mut().enumerate() {
            *x = self.point(i as u64).1
        }
        Ok(())
    }
}
pub struct History<'a> {
    pub first: u32,
    pub levels: &'a [u32],
}
impl History<'_> {
    /// Returns reference level and ratio. Day one needs only the M-3 publication.
    pub fn reference(&self, id: u32, day: u32, base: u32) -> Result<(u64, u64)> {
        if day == 0 || day > days(id) {
            return Err("invalid day");
        }
        let j = id
            .checked_sub(3)
            .and_then(|m| m.checked_sub(self.first))
            .ok_or("before history")? as usize;
        let a = *self.levels.get(j).ok_or("missing M-3")?;
        let b = if day == 1 {
            a
        } else {
            *self.levels.get(j + 1).ok_or("missing M-2")?
        };
        Ok(Daily::new(id, a, b, base)?.point((day - 1).into()))
    }
}
/// Raw interpolation for unrounded, projected or contract-specific levels.
pub fn interpolate(id: u32, day: u32, a: f64, b: f64) -> Result<f64> {
    if id >= 9999 * 12 || day == 0 || day > days(id) {
        return Err("invalid date");
    }
    if day == 1 {
        return positive(a);
    }
    let w = (day - 1) as f64 / days(id) as f64;
    positive(positive(a)? * (1. - w) + positive(b)? * w)
}
#[derive(Clone, Debug)]
pub struct Seasonality([f64; 12]);
impl Seasonality {
    /// Factors apply to growth INTO each calendar month, January first.
    pub fn new(factors: [f64; 12]) -> Result<Self> {
        let mut logs = [0.; 12];
        for (l, x) in logs.iter_mut().zip(factors) {
            *l = positive(x)?.ln()
        }
        let mean = logs.iter().sum::<f64>() / 12.;
        for x in &mut logs {
            *x = positive((*x - mean).exp())?
        }
        Ok(Self(logs))
    }
    pub fn fit(first: u32, levels: &[f64]) -> Result<Self> {
        if levels.len() < 13 || !(levels.len() - 1).is_multiple_of(12) {
            return Err("need whole years of monthly returns");
        }
        let mut sums = [0.; 12];
        for (i, p) in levels.windows(2).enumerate() {
            sums[(first as usize % 12 + i + 1) % 12] += positive(p[1])?.ln() - positive(p[0])?.ln()
        }
        Self::new(sums.map(|x| (x / ((levels.len() - 1) / 12) as f64).exp()))
    }
    pub fn factors(&self) -> [f64; 12] {
        self.0
    }
    pub fn multiplier(&self, start: u32, end: u32) -> f64 {
        if start > end {
            return 1. / self.multiplier(end, start);
        }
        (1..=(end - start) % 12)
            .map(|i| self.0[((start + i) % 12) as usize])
            .product()
    }
    pub fn adjust(&self, start: u32, end: u32, level: f64, remove: bool) -> Result<f64> {
        let m = self.multiplier(start, end);
        positive(if remove { level / m } else { level * m })
    }
}
/// Rebase a strip of pre-rounded reference levels, returning ratios scaled by 100000.
pub fn rebase(levels: &[u32], base: u32, out: &mut [u64]) -> Result<()> {
    if base == 0 || out.len() != levels.len() {
        return Err("invalid base or buffer");
    }
    let d = base as u64;
    // n < 2^49 and d < 2^32, so rounding 2^81/d up introduces
    // less than 1/d error. The reciprocal fits one word for d > 2^17.
    if d > (1 << 17) {
        let inv = (1u128 << 81).div_ceil(d as u128) as u64;
        for (&level, x) in levels.iter().zip(out) {
            let n = level as u64 * 100000 + d / 2;
            *x = ((n as u128 * inv as u128) >> 81) as u64;
        }
    } else {
        for (&level, x) in levels.iter().zip(out) {
            *x = (level as u64 * 100000 + d / 2) / d;
        }
    }
    Ok(())
}
