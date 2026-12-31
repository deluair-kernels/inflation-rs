//! Dated observations. Keep calendar gaps explicit until the calculation chooses its sample.
use crate::{
    curve::Curve,
    index::{days, month},
};
use serde::de::{Deserialize, Deserializer, Error as _, MapAccess, Visitor};
use std::{
    collections::{BTreeMap, BTreeSet},
    error::Error,
    fs::File,
    path::Path,
};

type ReadResult<T> = std::result::Result<T, Box<dyn Error>>;
type Row = BTreeMap<String, String>;

struct JsonRow(Row);

impl<'de> Deserialize<'de> for JsonRow {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Fields;
        impl<'de> Visitor<'de> for Fields {
            type Value = JsonRow;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a flat object with unique columns")
            }
            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<JsonRow, A::Error> {
                let mut row = Row::new();
                while let Some((key, value)) = map.next_entry::<String, serde_json::Value>()? {
                    let text = match value {
                        serde_json::Value::Null => String::new(),
                        serde_json::Value::String(s) => s,
                        serde_json::Value::Number(n) => n.to_string(),
                        _ => return Err(A::Error::custom("expected string, number or null")),
                    };
                    if row.insert(key, text).is_some() {
                        return Err(A::Error::custom("duplicate column"));
                    }
                }
                Ok(JsonRow(row))
            }
        }
        deserializer.deserialize_map(Fields)
    }
}

fn rows(path: &Path, mut consume: impl FnMut(Row) -> ReadResult<()>) -> ReadResult<()> {
    let file = File::open(path)?;
    if path.extension().is_some_and(|ext| ext == "json") {
        let records: Vec<JsonRow> = serde_json::from_reader(std::io::BufReader::new(file))?;
        for JsonRow(row) in records {
            consume(row)?;
        }
    } else {
        let mut csv = csv::ReaderBuilder::new()
            .trim(csv::Trim::All)
            .from_reader(file);
        let headers = csv.headers()?;
        if headers.iter().collect::<BTreeSet<_>>().len() != headers.len() {
            return Err("duplicate column".into());
        }
        for r in csv.deserialize() {
            consume(r?)?;
        }
    }
    Ok(())
}

fn number(s: &str) -> ReadResult<Option<f64>> {
    let s = s.trim();
    if ["", "NA", "NaN", "null", "N/A", "."]
        .iter()
        .any(|x| s.eq_ignore_ascii_case(x))
    {
        return Ok(None);
    }
    let x: f64 = s.parse()?;
    if !x.is_finite() {
        return Err("infinite input".into());
    }
    Ok(Some(x))
}

fn period(s: &str) -> ReadResult<u32> {
    let (y, m) = s.split_once('-').ok_or("expected YYYY-MM")?;
    if y.len() != 4 || m.len() != 2 || !y.bytes().chain(m.bytes()).all(|c| c.is_ascii_digit()) {
        return Err("expected YYYY-MM".into());
    }
    Ok(month(y.parse()?, m.parse()?)?)
}

pub struct Monthly {
    pub first: u32,
    /// Hundred-thousandths of an index point. Zero marks a missing publication.
    pub levels: Vec<u32>,
}
impl Monthly {
    pub fn read(path: impl AsRef<Path>) -> ReadResult<Self> {
        let mut map = BTreeMap::new();
        rows(path.as_ref(), |row| {
            let id = period(row.get("month").ok_or("missing month")?)?;
            let level = match number(row.get("level").ok_or("missing level")?)? {
                None => 0,
                Some(x) => {
                    let n = x * 100000.;
                    if !(1.0..=u32::MAX as f64).contains(&n.round()) || (n - n.round()).abs() > 1e-6
                    {
                        return Err("expected positive level with at most five decimals".into());
                    }
                    n.round() as u32
                }
            };
            if map.insert(id, level).is_some() {
                return Err("duplicate month".into());
            }
            Ok(())
        })?;
        let first = *map.keys().next().ok_or("no monthly data")?;
        let last = *map.keys().next_back().unwrap();
        let levels = (first..=last)
            .map(|i| map.get(&i).copied().unwrap_or_default())
            .collect();
        Ok(Self { first, levels })
    }
}

type Strip = BTreeMap<u32, f64>;
fn yields(path: &Path, prefix: &str) -> ReadResult<BTreeMap<String, Strip>> {
    let mut map = BTreeMap::new();
    rows(path, |mut row| {
        let date = row.remove("Date").ok_or("missing Date")?;
        let (ym, d) = date.rsplit_once('-').ok_or("expected YYYY-MM-DD")?;
        if d.len() != 2
            || !d.bytes().all(|c| c.is_ascii_digit())
            || !(1..=days(period(ym)?)).contains(&d.parse()?)
        {
            return Err("invalid date".into());
        }
        let mut nodes = Strip::new();
        let mut tenors = BTreeSet::new();
        for (k, v) in row {
            if let Some(s) = k.strip_prefix(prefix) {
                let t = s.parse::<u32>()?;
                if t == 0 || !tenors.insert(t) {
                    return Err("invalid or duplicate tenor".into());
                }
                if let Some(x) = number(&v)? {
                    nodes.insert(t, x / 100.);
                }
            }
        }
        if tenors.is_empty() {
            return Err(format!("no {prefix} tenors").into());
        }
        if map.insert(date, nodes).is_some() {
            return Err("duplicate date".into());
        }
        Ok(())
    })?;
    Ok(map)
}

pub struct Snapshot {
    pub date: String,
    pub nominal: Curve,
    pub real: Curve,
    pub growth: Curve,
    pub years: Vec<f64>,
}
/// Inner join on both date and annual maturity. Source rates are continuous percent.
pub fn snapshots(nominal: impl AsRef<Path>, real: impl AsRef<Path>) -> ReadResult<Vec<Snapshot>> {
    let nominal = yields(nominal.as_ref(), "SVENY")?;
    let real = yields(real.as_ref(), "TIPSY")?;
    let mut out = Vec::new();
    for (date, nodes) in nominal {
        let Some(tips) = real.get(&date) else {
            continue;
        };
        let mut n = Vec::new();
        let mut r = Vec::new();
        let mut years = Vec::new();
        for (year, y) in nodes {
            if let Some(&z) = tips.get(&year) {
                let t = year as f64;
                years.push(t);
                n.push((t, y));
                r.push((t, z));
            }
        }
        if years.is_empty() {
            continue;
        }
        let nominal = Curve::discount(&n)?;
        let real = Curve::discount(&r)?;
        let growth = Curve::breakeven(&nominal, &real, &years)?;
        out.push(Snapshot {
            date,
            nominal,
            real,
            growth,
            years,
        });
    }
    if out.is_empty() {
        return Err("no matched observations".into());
    }
    Ok(out)
}
