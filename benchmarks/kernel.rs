use inflation_core::{
    bond::{Bond, Fixing, Inputs, Payment},
    curve::Curve,
    index::{Market, Seasonality, month},
    option::{FloorBook, Jy, Model, Side, black},
};
use std::{hint::black_box, time::Instant};

use std::io::{BufWriter, Read, Write};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args()
        .skip(1)
        .map(|v| v.parse())
        .collect::<Result<Vec<usize>, _>>()?;
    let [n, m, workers] = args[..] else {
        return Err("expected nodes, scenarios, workers".into());
    };
    let mut bytes = Vec::new();
    std::io::stdin().read_to_end(&mut bytes)?;
    assert_eq!(bytes.len(), 8 * (3 * n + m));
    let x: Vec<_> = bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|b| f64::from_ne_bytes(*b))
        .collect();
    let book = FloorBook::new((0..n).map(|i| (x[i], x[n + i], x[2 * n + i])))?;
    let mut out = vec![0.; n * m];
    for _ in 0..11 {
        let start = Instant::now();
        book.price(black_box(&x[3 * n..]), black_box(&mut out), workers)?;
        black_box(&out);
        println!("{}", start.elapsed().as_nanos());
    }
    let mut file = BufWriter::new(std::fs::File::create("target/rust.bin")?);
    for price in out {
        file.write_all(&price.to_ne_bytes())?
    }
    file.flush()?;
    verify(&inflation_core::data::Monthly::read("data/cpi.csv")?.levels);
    Ok(())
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
    let strike = quotes[0].1;
    let cap = c.yoy_option(6, strike, Side::Cap, 1., &flat, &jy).unwrap();
    let floor = c
        .yoy_option(6, strike, Side::Floor, 1., &flat, &jy)
        .unwrap();
    assert!((cap - floor - c.yoy_pv(6, strike, 1., &flat, Some(&jy)).unwrap()).abs() < 1e-13);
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
        let (price, risk) = bond.price_and_risk(&m).unwrap();
        println!(
            "{:.17}\n{:.17}\n{:.17}",
            price.dirty, risk.ie01, risk.real_dv01
        );
    }

    let partially_fixed = [Payment::regular(
        Market::Tips,
        0.25,
        month(2024, 4).unwrap(),
        16,
        Fixing::Known(x[82] / x[81]),
        projected(1. / 12.),
    )
    .unwrap()];
    let bond = Bond {
        market: Market::Tips,
        face: 1.,
        coupon: 0.,
        accrued: 0.,
        payments: &partially_fixed,
    };
    let (price, risk) = bond.price_and_risk(&m).unwrap();
    println!(
        "{:.17}\n{:.17}\n{:.17}",
        price.principal_floor, risk.ie01, risk.real_dv01
    );
}
