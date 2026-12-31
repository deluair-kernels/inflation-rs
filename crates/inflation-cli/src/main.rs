use inflation_core::{
    curve::Curve,
    index::{Daily, days, month},
    option::{Side, black},
};
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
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

const USAGE: &str = "usage: inflation daily YEAR MONTH M-3 M-2 BASE | cap|floor GROSS_FORWARD STRIKE VARIANCE | zc YEARS TENOR=RATE ...";
