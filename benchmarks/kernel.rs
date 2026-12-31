use inflation_core::{
    bond::{Bond, Fixing, Inputs, Payment},
    curve::Curve,
    index::{History, Market, Seasonality, days, month, rebase},
    option::{FloorGrid, Jy, Model, Side, black},
};
use std::{hint::black_box, time::Instant};

fn main() {
    let levels: Vec<u32> = include_str!("cpi.txt")
        .split_whitespace()
        .map(|v| v.parse::<u32>().unwrap() * 100)
        .collect();
    let first = month(2018, 1).unwrap();
    let h = History {
        first,
        levels: &levels,
    };
    let mut bases = Vec::new();
    let mut strip = Vec::new();
    for j in 0..levels.len() as u32 - 1 {
        let id = first + j + 3;
        for day in 1..=days(id) {
            let x = h.reference(id, day, levels[0]).unwrap().0 as u32;
            if j < 60 { bases.push(x) } else { strip.push(x) }
        }
    }
    let mut out = vec![0; strip.len()];
    for _ in 0..11 {
        let start = Instant::now();
        let mut sum = 0_u64;
        for &b in black_box(&bases) {
            rebase(&strip, b, &mut out).unwrap();
            sum += out.iter().sum::<u64>();
        }
        println!("{} {}", start.elapsed().as_nanos(), black_box(sum))
    }
    // One-year gross-ratio stresses with a 365-day lookback.
    let forwards: Vec<_> = strip
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let base = if i < 365 {
                bases[bases.len() - 365 + i]
            } else {
                strip[i - 365]
            };
            x as f64 / base as f64
        })
        .collect();
    let variances: Vec<f64> = levels[..60]
        .windows(13)
        .map(|year| {
            year.windows(2)
                .map(|w| (w[1] as f64 / w[0] as f64).ln().powi(2))
                .sum()
        })
        .collect();
    let grid = FloorGrid::default();
    let mut scratch = vec![0.; forwards.len()];
    for _ in 0..11 {
        let start = Instant::now();
        let sum = grid
            .sum(&forwards, black_box(&variances), &mut scratch)
            .unwrap();
        println!(
            "{} {}",
            start.elapsed().as_nanos(),
            (black_box(sum) * 1e8).round() as u64
        );
    }
    verify(&levels);
}
fn verify(levels: &[u32]) {
    let x = levels
        .iter()
        .map(|&n| n as f64 / 100000.)
        .collect::<Vec<_>>();
    let season = Seasonality::fit(0, &x[..73]).unwrap();
    for f in season.factors() {
        println!("{f:.17}")
    }
    let q: Vec<_> = (1..=6)
        .map(|i| (i as f64, (x[12 * i] / x[0]).powf(1. / i as f64) - 1.))
        .collect();
    let c = Curve::zciis(&q).unwrap();
    let flat = Curve::factors(&[(6., 1.)]).unwrap();
    let vol = (x
        .windows(2)
        .map(|w| (w[1] / w[0]).ln().powi(2))
        .sum::<f64>()
        * 12.
        / 83.)
        .sqrt();
    // Dimensionless integration identities, not a calibration.
    let jy = Jy {
        mean_reversion: [1., 0.5],
        sigma: [vol / 2., vol / 3., vol],
        rho: [0.5, -0.25, 0.25],
    };
    let (adj, v) = jy.moments(2., 3., 3.25).unwrap();
    println!("{adj:.17}\n{v:.17}");
    let f = c.forward(2., 3.).unwrap() * adj;
    for side in [Side::Cap, Side::Floor] {
        println!("{:.17}", black(side, f, 1., v).unwrap())
    }
    let quotes = [1, 3, 6].map(|i| (i, c.yoy_par(i, &flat, Some(&jy)).unwrap()));
    let boot = Curve::yoyis(&quotes, &flat, Some(&jy)).unwrap();
    for (i, k) in quotes {
        assert!(boot.yoy_pv(i, k, 1., &flat, Some(&jy)).unwrap().abs() < 1e-13)
    }
    for (t, k) in q {
        assert!(c.zc_pv(t, k, 1., &flat).unwrap().abs() < 1e-13)
    }
    let m = Inputs {
        nominal: &flat,
        growth: &c,
        model: &jy,
        smile: None,
    };
    let projected = |time| Fixing::Projected { time, scale: 1. };
    for market in [Market::Tips, Market::OatEi, Market::Linker] {
        let p = [Payment::regular(
            market,
            3.25,
            month(2024, 4).unwrap(),
            16,
            projected(3.),
            projected(3. + 1. / 12.),
        )
        .unwrap()];
        let bond = Bond {
            market,
            face: 1.,
            coupon: 0.,
            accrued: 0.,
            payments: &p,
        };
        let price = bond.price(&m).unwrap();
        let risk = bond.risk(&m).unwrap();
        println!(
            "{:.17}\n{:.17}\n{:.17}",
            price.dirty, risk.ie01, risk.real_dv01
        );
    }
}
