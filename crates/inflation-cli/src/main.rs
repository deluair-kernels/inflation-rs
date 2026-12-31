use inflation_core::{
    curve::Curve,
    data::{Monthly, snapshots},
    index::{Daily, History, days, month},
    option::{Side, black},
    season::Errors,
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [cmd, path, year, m, base] if cmd == "schedule" => {
            let file = Monthly::read(path)?;
            let h = History {
                first: file.first,
                levels: &file.levels,
            };
            let id = month(year.parse()?, m.parse()?)?;
            let base = base.parse()?;
            let points = (1..=days(id))
                .map(|d| h.reference(id, d, base))
                .collect::<inflation_core::Result<Vec<_>>>()?;
            println!("day,reference,ratio");
            for (i, (level, ratio)) in points.into_iter().enumerate() {
                println!(
                    "{},{:.5},{:.5}",
                    i + 1,
                    level as f64 / 1e5,
                    ratio as f64 / 1e5
                )
            }
        }
        [cmd, path, method] if cmd == "season" => {
            let errors = match method.as_str() {
                "hc0" => Errors::HC0,
                "hc1" => Errors::HC1,
                "hc2" => Errors::HC2,
                "hc3" => Errors::HC3,
                "crv1" => Errors::CRV1,
                "crv2" => Errors::CRV2,
                "crv3" => Errors::CRV3,
                s if s.starts_with("hac=") => Errors::Hac(s[4..].parse()?),
                s if s.starts_with("bootstrap=") => Errors::YearBootstrap {
                    draws: s[10..].parse()?,
                    seed: 0,
                },
                _ => return Err(USAGE.into()),
            };
            let fit = Monthly::read(path)?.estimate(errors)?;
            eprintln!("years={} residual_rms={:.12}", fit.years, fit.residual_rms);
            println!("month,returns,factor,log_se");
            for (i, f) in fit.season.factors().iter().enumerate() {
                println!(
                    "{},{},{:.15},{:.15}",
                    i + 1,
                    fit.counts[i],
                    f,
                    fit.log_se[i]
                );
            }
        }
        [cmd, n, r] if cmd == "breakeven" => {
            use std::io::{BufWriter, Write, stdout};
            let curves = snapshots(n, r)?;
            let mut out = BufWriter::new(stdout().lock());
            writeln!(out, "date,years,continuous,annual")?;
            for c in curves {
                for t in c.years {
                    writeln!(
                        out,
                        "{},{},{:.16},{:.16}",
                        c.date,
                        t,
                        c.growth.log_factor(t)? / t,
                        c.growth.annual(t)?
                    )?
                }
            }
            out.flush()?;
        }
        [cmd, y, m, a, b, base] if cmd == "daily" => {
            let id = month(y.parse()?, m.parse()?)?;
            let mut out = [0; 31];
            let slice = &mut out[..days(id) as usize];
            Daily::new(id, a.parse()?, b.parse()?, base.parse()?)?.fill(slice)?;
            for (i, x) in slice.iter().enumerate() {
                println!("{:02},{:.5}", i + 1, *x as f64 / 100000.)
            }
        }
        [cmd, f, k, v] if cmd == "floor" || cmd == "cap" => {
            let side = if cmd == "floor" {
                Side::Floor
            } else {
                Side::Cap
            };
            let price = black(side, f.parse()?, k.parse()?, v.parse()?)?;
            println!("{price:.15}");
        }
        [cmd, t, nodes @ ..] if cmd == "zc" => {
            let mut q = Vec::new();
            for node in nodes {
                let (m, r) = node.split_once('=').ok_or("expected maturity=rate")?;
                q.push((m.parse()?, r.parse()?))
            }
            println!("{:.15}", Curve::zciis(&q)?.annual(t.parse()?)?)
        }
        _ => return Err(USAGE.into()),
    }
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("{e}");
        std::process::exit(2)
    }
}

const USAGE: &str = "usage: inflation schedule FILE YEAR MONTH BASE | season FILE hc0..hc3|crv1..crv3|hac=LAGS|bootstrap=DRAWS | breakeven NOMINAL REAL | daily YEAR MONTH M-3 M-2 BASE | cap|floor GROSS_FORWARD STRIKE VARIANCE | zc YEARS TENOR=RATE ...";
