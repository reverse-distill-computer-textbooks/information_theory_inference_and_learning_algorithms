// Forward–backward for two states and binary observations.
type Row = [f64; 2];
type Matrix = [Row; 2];

const INITIAL: Row = [0.6, 0.4];
const TRANSITIONS: Matrix = [[0.8, 0.2], [0.3, 0.7]];
const EMISSIONS: Matrix = [[0.9, 0.1], [0.25, 0.75]];

fn infer(
    initial: Row,
    transitions: Matrix,
    emissions: Matrix,
    observed: &[usize],
) -> Result<Option<(f64, Vec<Row>)>, &'static str> {
    for row in [initial, transitions[0], transitions[1], emissions[0], emissions[1]] {
        if row.iter().any(|&v| !v.is_finite() || v < 0.0)
            || (row.iter().sum::<f64>() - 1.0).abs() > 1e-12
        {
            return Err("rows must each specify a binary distribution");
        }
    }
    if observed.iter().any(|&y| y > 1) {
        return Err("observations must be binary");
    }
    if observed.is_empty() {
        return Ok(Some((0.0, Vec::new())));
    }
    let mut forward: Vec<Row> = Vec::with_capacity(observed.len());
    let mut log_evidence = 0.0;
    for &y in observed {
        let prior = match forward.last() {
            None => initial,
            Some(p) => std::array::from_fn(|j| p[0] * transitions[0][j] + p[1] * transitions[1][j]),
        };
        let raw: Row = std::array::from_fn(|j| prior[j] * emissions[j][y]);
        let scale = raw[0] + raw[1];
        if scale == 0.0 {
            return Ok(None);
        }
        forward.push(raw.map(|a| a / scale));
        log_evidence += scale.ln();
    }
    let mut smoothed = vec![[0.0; 2]; observed.len()];
    let mut backward = [1.0, 1.0];
    for t in (0..observed.len()).rev() {
        let row: Row = std::array::from_fn(|j| forward[t][j] * backward[j]);
        let sum = row[0] + row[1];
        smoothed[t] = row.map(|g| g / sum);
        if t > 0 {
            let y = observed[t];
            backward = std::array::from_fn(|i| {
                (0..2).map(|j| transitions[i][j] * emissions[j][y] * backward[j]).sum()
            });
            let top = backward[0].max(backward[1]);
            backward = backward.map(|b| b / top);
        }
    }
    Ok(Some((log_evidence, smoothed)))
}

fn main() {
    let (l, rows) = infer(INITIAL, TRANSITIONS, EMISSIONS, &[0, 1, 1, 0]).unwrap().unwrap();
    println!("log P(y)={l:.6}");
    println!("P(X_t=1|y): {}", rows.iter().map(|r| format!("{:.6}",r[1])).collect::<Vec<_>>().join(" "));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn oracle(initial: Row, transitions: Matrix, emissions: Matrix, y: &[usize])
      -> Option<(f64, Vec<Row>)> {
        if y.is_empty() {
            return Some((0.0, vec![]));
        }
        let mut evidence = 0.0;
        let mut marginals = vec![[0.0, 0.0]; y.len()];
        for path in 0..(1 << y.len()) {
            let states: Vec<_> = (0..y.len()).map(|t| (path >> t) & 1).collect();
            let mut w = initial[states[0]] * emissions[states[0]][y[0]];
            for t in 1..y.len() {
                w *= transitions[states[t-1]][states[t]] * emissions[states[t]][y[t]];
            }
            evidence += w;
            for (row, x) in marginals.iter_mut().zip(states) {
                row[x] += w;
            }
        }
        (evidence > 0.0).then(|| {
            (evidence.ln(), marginals.into_iter().map(|row| row.map(|x| x/evidence)).collect())
        })
    }

    #[test]
    fn compares_all_short_sequences_to_path_enumeration() {
        for (p, a, b) in [
            (INITIAL, TRANSITIONS, EMISSIONS),
            ([1.0,0.0], [[1.0,0.0],[0.0,1.0]], [[1.0,0.0],[0.0,1.0]]),
            ([0.5,0.5], [[0.0,1.0],[1.0,0.0]], EMISSIONS),
        ] {
            for n in 0..=6 {
                for obs in 0..(1 << n) {
                    let y: Vec<_> = (0..n).map(|i| (obs >> i) & 1).collect();
                    match (infer(p,a,b,&y).unwrap(), oracle(p,a,b,&y)) {
                        (None, None) => {}
                        (Some((l, rows)), Some((reference, expected))) => {
                            assert!((l-reference).abs() < 1e-12);
                            assert_eq!(rows.len(), expected.len());
                            for (r, e) in rows.iter().zip(expected) {
                                for (x, v) in r.iter().zip(e) {
                                    assert!((x-v).abs() < 1e-12);
                                }
                            }
                        }
                        _ => panic!("disagreement on {y:?}"),
                    }
                }
            }
        }
    }

    #[test]
    fn finite_log_evidence_when_unscaled_likelihood_underflows() {
        let (l, rows) = infer(INITIAL, TRANSITIONS, EMISSIONS, &vec![1;4000]).unwrap().unwrap();
        assert!(l < -745.0 && l.is_finite() && l.exp() == 0.0);
        assert!(rows.iter().all(|r| (r[0]+r[1]-1.0).abs() < 1e-12));
        assert!(infer(INITIAL, TRANSITIONS, EMISSIONS, &[2]).is_err());
    }
}
