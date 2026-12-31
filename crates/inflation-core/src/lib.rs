//! Annual decimal rates, times in years, and cash values in face currency.
pub mod bond;
pub mod curve;
pub mod index;
pub mod option;
pub type Result<T> = std::result::Result<T, &'static str>;
fn finite(x: f64) -> Result<f64> {
    x.is_finite().then_some(x).ok_or("nonfinite value")
}
fn positive(x: f64) -> Result<f64> {
    finite(x).and_then(|x| {
        if x > 0. {
            Ok(x)
        } else {
            Err("expected positive value")
        }
    })
}
pub mod data;
pub mod season;
