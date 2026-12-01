use anyhow::{bail, Context, Result};
use rug::{Integer, Rational};

pub type Q = Rational;

pub fn parse_q(s: &str) -> Result<Q> {
    let s = s.trim();

    let (n, d) = if let Some((num, den)) = s.split_once('/') {
        let n = Integer::parse(num.trim())
            .map(Integer::from)
            .with_context(|| format!("bad numerator `{num}`"))?;
        let d = Integer::parse(den.trim())
            .map(Integer::from)
            .with_context(|| format!("bad denominator `{den}`"))?;
        (n, d)
    } else {
        let n = Integer::parse(s)
            .map(Integer::from)
            .with_context(|| format!("bad integer rational `{s}`"))?;
        (n, Integer::from(1))
    };

    if d == 0 {
        bail!("zero denominator in rational `{s}`");
    }

    Ok(Q::from((n, d)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rational_parsing_is_canonical() {
        assert_eq!(
            parse_q("-6/-8").unwrap(),
            Q::from((Integer::from(3), Integer::from(4)))
        );
        assert_eq!(parse_q("10/5").unwrap(), Q::from(2));
        assert!(parse_q("1/0").is_err());
    }
}
