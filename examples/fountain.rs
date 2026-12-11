#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    NeedMore,
    Inconsistent,
    Recovered(Vec<u8>),
}

fn repair(source: &[u8], mask: u32) -> Option<u8> {
    if source.is_empty() || source.len() > 32 || mask == 0
        || (mask as u64) >= (1u64 << source.len()) {
        return None;
    }
    Some(source.iter().enumerate().filter(|(i, _)| mask & (1 << i) != 0)
        .fold(0, |r, (_, &x)| r ^ x))
}

fn recover(width: usize, received: &[(u32, u8)]) -> Result<Outcome, &'static str> {
    if !(1..=32).contains(&width) {
        return Err("teaching decoder supports 1–32 symbols");
    }
    let mut rows: Vec<Option<(u32, u8)>> = vec![None; width];
    for &(mut mask, mut payload) in received {
        if mask == 0 || (mask as u64) >= (1u64 << width) {
            return Err("invalid packet");
        }
        loop {
            if mask == 0 {
                if payload != 0 {
                    return Ok(Outcome::Inconsistent);
                }
                break;
            }
            let p = (u32::BITS - 1 - mask.leading_zeros()) as usize;
            match rows[p] {
                Some((m, b)) => {
                    mask ^= m;
                    payload ^= b;
                }
                None => {
                    rows[p] = Some((mask, payload));
                    break;
                }
            }
        }
    }
    if rows.iter().any(Option::is_none) {
        return Ok(Outcome::NeedMore);
    }
    let mut result = Vec::with_capacity(width);
    for (mask, mut payload) in rows.into_iter().flatten() {
        for (j, &known) in result.iter().enumerate() {
            if mask & (1 << j) != 0 {
                payload ^= known;
            }
        }
        result.push(payload);
    }
    Ok(Outcome::Recovered(result))
}

fn main() {
    let source = [0x42, 0x91, 0x2f];
    let packets: Vec<_> = [0b011, 0b101, 0b111].into_iter()
        .map(|m| (m, repair(&source, m).unwrap())).collect();
    assert_eq!(recover(3, &packets[..2]).unwrap(), Outcome::NeedMore);
    println!("need more");
    let Outcome::Recovered(data) = recover(3, &packets).unwrap() else { panic!("expected full rank"); };
    println!("recovered {}", data.iter().map(|v| format!("{v:02x}")).collect::<Vec<_>>().join(" "));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bits(n: u8) -> [u8; 3] { [n & 1, (n >> 1) & 1, n >> 2] }

    #[test]
    fn all_three_symbol_mask_sets_and_binary_sources() {
        for mask_set in 0..128 {
            let masks = (1..=7).filter(|&m| mask_set & (1 << (m - 1)) != 0);
            for src in 0..8 {
                let packets: Vec<_> = masks.clone().map(|m| (m, repair(&bits(src),m).unwrap())).collect();
                // The observations separate sources iff no other source has the same projection.
                let count = (0..8).filter(|&u| {
                    let a = bits(u);
                    packets.iter().all(|&(m,b)| {
                        (0..3).filter(|j| m & (1 << j) != 0).map(|j| a[j] as u32)
                            .sum::<u32>() % 2 == b as u32
                    })
                }).count();
                let expected = if count == 1 { Outcome::Recovered(bits(src).to_vec()) }
                               else { Outcome::NeedMore };
                assert_eq!(recover(3,&packets).unwrap(), expected);
            }
        }
    }

    #[test]
    fn full_rank_without_singletons_and_conflicting_equations() {
        let src = [0x42, 0x91, 0x2f];
        let mut ps: Vec<_> = [3,5,7].into_iter().map(|m| (m,repair(&src,m).unwrap())).collect();
        ps.push(ps[0]);
        assert_eq!(recover(3,&ps).unwrap(), Outcome::Recovered(src.to_vec()));
        ps.push((ps[0].0,ps[0].1 ^ 128));
        assert_eq!(recover(3,&ps).unwrap(), Outcome::Inconsistent);
        assert!(recover(3,&[(8,1)]).is_err());
        assert!(recover(0,&[]).is_err());
    }
}
