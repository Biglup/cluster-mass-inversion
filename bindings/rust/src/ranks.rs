// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

//! Diagnostics for equal-length chains. Average tied ranks before Blom normalization.
use super::sampling::{DRAWS, HALF, SPLITS};
use std::sync::OnceLock;

// All Blom scores for 4000 draws lie inside [-4,4]. Invert the normal CDF by
// bisection. The positive series integrates exp(-x²/2) without tail cancellation.
fn normal_score(rank: f64) -> f64 {
    let target = (rank - 0.375) / (DRAWS as f64 + 0.25) - 0.5;
    let (mut low, mut high) = (0.0, 4.0);
    for _ in 0..46 {
        let x: f64 = (low + high) * 0.5;
        let (mut sum, mut term) = (x, x);
        for odd in (3..=97).step_by(2) {
            term *= x * x / odd as f64;
            sum += term;
            if term < f64::EPSILON * sum {
                break;
            }
        }
        let area = sum * (-x * x / 2.).exp() / (2. * std::f64::consts::PI).sqrt();
        if area < target.abs() {
            low = x;
        } else {
            high = x;
        }
    }
    target.signum() * low
}

fn normalize(values: &[f64], order: &[usize]) -> Vec<f64> {
    static SCORES: OnceLock<Vec<f64>> = OnceLock::new();
    let table = SCORES.get_or_init(|| {
        (0..=2 * DRAWS)
            .map(|i| normal_score(i as f64 / 2.))
            .collect()
    });
    let mut output = vec![0.; DRAWS];
    let mut start = 0;
    while start < DRAWS {
        let mut end = start + 1;
        while end < DRAWS && values[order[start]] == values[order[end]] {
            end += 1;
        }
        for &i in &order[start..end] {
            output[i] = table[start + end + 1];
        }
        start = end;
    }
    output
}

// Center each split in place for the subsequent lag products.
fn variances(scores: &mut [f64]) -> (f64, f64, f64) {
    let mut means = [0.; SPLITS];
    for (chunk, mean) in scores.chunks_exact_mut(HALF).zip(&mut means) {
        *mean = chunk.iter().sum::<f64>() / HALF as f64;
        for v in chunk {
            *v -= *mean;
        }
    }
    let avg = means.iter().sum::<f64>() / SPLITS as f64;
    let within = scores.iter().map(|v| v * v).sum::<f64>() / (SPLITS * (HALF - 1)) as f64;
    let between = means.iter().map(|m| (m - avg).powi(2)).sum::<f64>() / (SPLITS - 1) as f64;
    let pooled = within * (HALF - 1) as f64 / HALF as f64 + between;
    let rhat = if pooled == 0. {
        1.
    } else {
        (pooled / within).sqrt()
    };
    (rhat, within, pooled)
}

pub(super) fn diagnostics(values: &[f64]) -> (f64, f64) {
    let mut order: Vec<_> = (0..DRAWS).collect();
    order.sort_unstable_by(|&a, &b| values[a].total_cmp(&values[b]));
    let mut scores = normalize(values, &order);
    let (rank, within, pooled) = variances(&mut scores);
    if pooled == 0. {
        return (1., 0.);
    }
    let median = (values[order[DRAWS / 2]] + values[order[DRAWS / 2 - 1]]) * 0.5;
    let folded: Vec<_> = values.iter().map(|x| (x - median).abs()).collect();
    order.sort_unstable_by(|&a, &b| folded[a].total_cmp(&folded[b]));
    let (scale, _, _) = variances(&mut normalize(&folded, &order));
    let correlation = |lag: usize| {
        if lag == 0 {
            return 1.;
        }
        let mut sum = 0.;
        for row in scores.chunks_exact(HALF) {
            sum += row.iter().zip(&row[lag..]).map(|(x, y)| x * y).sum::<f64>();
        }
        1. - (within - sum / DRAWS as f64) / pooled
    };
    let mut previous = f64::INFINITY;
    let mut total = 0.;
    for lag in (0..HALF).step_by(2) {
        previous = previous.min(correlation(lag) + correlation(lag + 1));
        if previous <= 0. {
            break;
        }
        total += previous;
    }
    (rank.max(scale), DRAWS as f64 / (2. * total - 1.).max(1.))
}
