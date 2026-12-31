use inflation_core::{
    bond::{Bond, Fixing, Inputs, Payment},
    curve::Curve,
    index::{History, Market, Seasonality, days, month, rebase},
    option::{FloorGrid, ForwardMarket, Jy, Model, Side, Smile, black},
};
fn levels() -> Vec<u32> {
    include_str!("../../../benchmarks/cpi.txt")
        .split_whitespace()
        .map(|x| x.parse::<u32>().unwrap() * 100)
        .collect()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-13, "{a} != {b}")
}

#[test]
fn calendar_and_last_publication() {
    let x = levels();
    let id = month(2025, 3).unwrap();
    let h = History {
        first: month(2018, 1).unwrap(),
        levels: &x,
    };
    assert_eq!(h.reference(id, 1, x[83]), Ok((x[83] as u64, 100000)));
    assert!(h.reference(id, 2, x[83]).is_err());
    assert_eq!(days(month(2000, 2).unwrap()), 29);
    assert_eq!(days(month(2100, 2).unwrap()), 28);
    assert!(h.reference(month(2023, 2).unwrap(), 29, x[0]).is_err());
}
#[test]
fn reciprocal_matches_integer_division() {
    let mut x = levels();
    x.extend([1, 2, 131071, 131072, 131073, u32::MAX]);
    let mut out = vec![0; x.len()];
    for &base in &x {
        rebase(&x, base, &mut out).unwrap();
        for (&a, &y) in x.iter().zip(&out) {
            assert_eq!(y, (a as u64 * 100000 + (base / 2) as u64) / base as u64)
        }
    }
}
#[test]
fn seasonal_cycle_and_reversal() {
    let x = levels().into_iter().map(f64::from).collect::<Vec<_>>();
    let s = Seasonality::fit(0, &x[..73]).unwrap();
    close(s.factors().iter().product(), 1.);
    for i in 0..84 {
        close(s.multiplier(0, i) * s.multiplier(i, 0), 1.);
        close(s.multiplier(i, i + 12), 1.);
    }
}
#[test]
fn bootstrap_reprices_nonflat_discounted_swaps() {
    let x = levels();
    let nodes = (1..=6)
        .map(|i| (i as f64, x[0] as f64 / x[12 * i] as f64))
        .collect::<Vec<_>>();
    let df = Curve::factors(&nodes).unwrap();
    let unit = Curve::factors(&[(6., 1.)]).unwrap();
    let c = Curve::breakeven(&df, &unit, &[1., 2., 3., 4., 5., 6.]).unwrap();
    for (t, d) in nodes {
        close(c.at(t).unwrap() * d, 1.)
    }
    let quotes = [1, 2, 4, 6].map(|i| (i, c.yoy_par(i, &df, None).unwrap()));
    let recovered = Curve::yoyis(&quotes, &df, None).unwrap();
    for (i, k) in quotes {
        close(recovered.yoy_pv(i, k, 1., &df, None).unwrap(), 0.)
    }
    assert!(recovered.at(7.).is_err());
    assert!(Curve::zciis(&[(1., -1.)]).is_err());
}
#[test]
fn forward_market_and_jy_limits() {
    let x = levels();
    let v = (x[1] as f64 / x[0] as f64).ln();
    let m = ForwardMarket {
        buckets: &[(1., v), (3., 2. * v)],
        nominal_sigma: 0.,
        correlation: 0.,
    };
    let (a, b) = m.moments(1., 2., 2.).unwrap();
    close(a, (-v * v).exp());
    close(b, 2. * v * v);
    let jy = Jy {
        mean_reversion: [0.; 2],
        sigma: [0., 0., v],
        rho: [0.; 3],
    };
    close(jy.moments(1., 3., 4.).unwrap().1, 2. * v * v);
    assert!(
        Jy {
            rho: [1., 1., -1.],
            ..jy
        }
        .moments(0., 1., 1.)
        .is_err()
    );
    let smile = Smile(&[(-v, v * v), (v, 2. * v * v)]);
    close(smile.variance(1., 1.).unwrap(), 1.5 * v * v);
    assert!(smile.variance(1., 2.).is_err());
}
#[test]
fn floor_grid_matches_scalar_and_parity() {
    let grid = FloorGrid::default();
    for i in -1024..=1024 {
        let z = 1. / 32.;
        let f = (i as f64 / 128. * z).exp();
        let put = black(Side::Floor, f, 1., z * z).unwrap();
        close(black(Side::Cap, f, 1., z * z).unwrap() - put, f - 1.);
        close(grid.sum(&[f], &[z * z], &mut [0.]).unwrap(), put)
    }
}
#[test]
fn fixed_deflation_protects_only_principal() {
    let x = levels();
    let ratio = x[82] as f64 / x[81] as f64;
    assert!(ratio < 1.);
    let unit = Curve::factors(&[(1., 1.)]).unwrap();
    let model = Jy {
        mean_reversion: [0.; 2],
        sigma: [0.; 3],
        rho: [0.; 3],
    };
    let m = Inputs {
        nominal: &unit,
        growth: &unit,
        model: &model,
        smile: None,
    };
    for market in [Market::Tips, Market::Linker, Market::OatEi] {
        let p = [Payment::regular(
            market,
            1.,
            month(2025, 2).unwrap(),
            1,
            Fixing::Known(ratio),
            Fixing::Known(ratio),
        )
        .unwrap()];
        let b = Bond {
            market,
            face: 1.,
            coupon: 1.,
            accrued: 0.,
            payments: &p,
        };
        let price = b.price(&m).unwrap();
        let redemption = if market == Market::Linker { ratio } else { 1. };
        close(price.principal_floor, redemption - ratio);
        close(price.dirty, redemption + ratio / market.frequency() as f64);
        close(b.risk(&m).unwrap().ie01, 0.);
    }
}
