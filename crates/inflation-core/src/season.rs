//! Inference for the twelve centered log seasonal effects.
use crate::{Result, data::Monthly, index::Seasonality};
use rand::{Rng, SeedableRng, rngs::StdRng};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug)]
pub enum Errors {
    HC0,
    HC1,
    HC2,
    HC3,
    CRV1,
    CRV2,
    CRV3,
    Hac(usize),
    YearBootstrap { draws: usize, seed: u64 },
}

pub struct Fit {
    pub season: Seasonality,
    pub counts: [usize; 12],
    pub years: usize,
    pub residual_rms: f64,
    pub log_se: [f64; 12],
}

impl Monthly {
    /// One dummy per destination month. A calendar year contains at most one
    /// observation of each month, so its block of the hat matrix is diagonal.
    pub fn estimate(&self, errors: Errors) -> Result<Fit> {
        let mut obs = Vec::new();
        let mut counts = [0usize; 12];
        let mut sums = [0.; 12];
        let mut groups = BTreeMap::new();
        for (i, p) in self.levels.windows(2).enumerate() {
            if p.contains(&0) {
                continue;
            }
            let id = self.first as usize + i + 1;
            let j = id % 12;
            let r = (f64::from(p[1]) / f64::from(p[0])).ln();
            counts[j] += 1;
            sums[j] += r;
            let g = groups.len();
            obs.push((id, r, *groups.entry(id / 12).or_insert(g)));
        }
        // Exact thin SVD of the one-hot design: V=I, S_j=sqrt(n_j),
        // U_ij=X_ij/S_j. A zero singular value leaves a month unidentified.
        let singular = counts.map(|n| (n as f64).sqrt());
        if singular.contains(&0.) {
            return Err("rank deficient: missing calendar month");
        }
        let n = obs.len();
        let years = groups.len();
        if n <= 12 || years < 2 {
            return Err("insufficient residual degrees of freedom");
        }
        let means: [f64; 12] = std::array::from_fn(|j| sums[j] / singular[j] / singular[j]);
        let season = Seasonality::new(means.map(f64::exp))?;
        let mut rss = 0.;
        let mut scores = Vec::with_capacity(n);
        let mut cluster = vec![[0.; 12]; years];
        for &(id, r, g) in &obs {
            let j = id % 12;
            let e = r - means[j];
            rss += e * e;
            let h = 1. / counts[j] as f64;
            let scale = match errors {
                Errors::HC2 | Errors::CRV2 => (1. - h).sqrt(),
                Errors::HC3 | Errors::CRV3 => 1. - h,
                _ => 1.,
            };
            if scale == 0. {
                return Err("unit leverage");
            }
            let influence = e * h / scale;
            let mut score = [-influence / 12.; 12];
            score[j] += influence;
            for (x, y) in cluster[g].iter_mut().zip(score) {
                *x += y
            }
            scores.push((id, score));
        }
        let mut variance = [0.; 12];
        let df = (n - 1) as f64 / (n - 12) as f64;
        match errors {
            Errors::YearBootstrap { draws, seed } => {
                if draws < 2 {
                    return Err("need at least two bootstrap draws");
                }
                let mut rng = StdRng::seed_from_u64(seed);
                let mut avg = [0.; 12];
                let mut weights = vec![0usize; years];
                for b in 1..=draws {
                    weights.fill(0);
                    for _ in 0..years {
                        weights[rng.random_range(0..years)] += 1
                    }
                    let mut totals = [0.; 12];
                    let mut count = [0usize; 12];
                    for &(id, x, g) in &obs {
                        totals[id % 12] += weights[g] as f64 * x;
                        count[id % 12] += weights[g];
                    }
                    if count.contains(&0) {
                        return Err("rank deficient bootstrap draw");
                    }
                    for (v, c) in totals.iter_mut().zip(count) {
                        *v /= c as f64
                    }
                    let center = totals.iter().sum::<f64>() / 12.;
                    for j in 0..12 {
                        let x = totals[j] - center;
                        let delta = x - avg[j];
                        avg[j] += delta / b as f64;
                        variance[j] += delta * (x - avg[j]);
                    }
                }
                variance = variance.map(|x| x / (draws - 1) as f64);
            }
            Errors::CRV1 | Errors::CRV2 | Errors::CRV3 => {
                let scale = match errors {
                    Errors::CRV1 => df * years as f64 / (years - 1) as f64,
                    Errors::CRV3 => (years - 1) as f64 / years as f64,
                    _ => 1.,
                };
                for row in cluster {
                    for (x, y) in variance.iter_mut().zip(row) {
                        *x += scale * y * y
                    }
                }
            }
            _ => {
                let scale = if matches!(errors, Errors::HC1) {
                    n as f64 / (n - 12) as f64
                } else {
                    1.
                };
                for (i, (id, row)) in scores.iter().enumerate() {
                    for (x, y) in variance.iter_mut().zip(row) {
                        *x += scale * y * y
                    }
                    if let Errors::Hac(lag) = errors {
                        for (past, other) in scores[..i].iter().rev() {
                            let distance = id - past;
                            if distance > lag {
                                break;
                            }
                            let weight = 1. - distance as f64 / (lag as f64 + 1.);
                            for j in 0..12 {
                                variance[j] += 2. * weight * row[j] * other[j]
                            }
                        }
                    }
                }
            }
        }
        Ok(Fit {
            season,
            counts,
            years,
            residual_rms: (rss / n as f64).sqrt(),
            log_se: variance.map(|v| v.max(0.).sqrt()),
        })
    }
}
