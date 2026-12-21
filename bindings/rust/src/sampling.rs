// Author: Angel Castillo <angel.castillob@protonmail.com>
// Copyright 2026 Biglup Labs
// SPDX-License-Identifier: Apache-2.0

//! Deterministic chains and posterior summaries in the C model's physical units.
use super::{EXTRA_PARAMETERS, Error, Prepared, check, native};

const SEEDS: [u32; 4] = [19321, 53239, 81929, 114283];
const KEEP: usize = 1000;
pub(super) const DRAWS: usize = KEEP * SEEDS.len();
const THIN: i32 = 24;
pub(super) const HALF: usize = KEEP / 2;
pub(super) const SPLITS: usize = 2 * SEEDS.len();
const MASS_TOL: f64 = 1e-9;
const FIXED_DEPLETION: i32 = 8;
const PHYSICAL_ONLY: i32 = 16;

/// Optional joint-model controls. The default fits lensing alone.
#[derive(Default, Debug, Clone, Copy)]
pub struct FitOptions<'a> {
    pub velocities: bool,
    pub exact_annuli: bool,
    pub fixed_depletion: bool,
    pub physical_only: bool,
    pub mass_radii: Option<&'a [f64]>,
    pub keep_draws: bool,
}

/// Biweight location, sample deviation, marginal interval and split R-hat.
#[derive(Debug, Clone, Copy)]
pub struct Estimate {
    pub center: f64,
    pub sd: f64,
    pub lo: f64,
    pub hi: f64,
    pub split: Option<f64>,
}

/// Signed spherical masses on a radial grid. Fractions are computed before sorting.
#[derive(Debug)]
pub struct MassBands {
    pub radii: Vec<f64>,
    pub quantiles: Vec<[f64; 3]>,
    pub negative_fraction: Vec<f64>,
    pub drop_fraction: Vec<f64>,
    pub any_negative_fraction: f64,
    pub any_drop_fraction: f64,
}

/// Summaries of one likelihood. Covariance and optional raw chains are row-major.
#[derive(Debug)]
pub struct Fit {
    pub density: Vec<Estimate>,
    pub covariance: Vec<f64>,
    pub mass: Vec<Estimate>,
    pub sphere: Option<Vec<Estimate>>,
    pub predicted: Vec<Estimate>,
    pub depletion: Option<Estimate>,
    pub parameters: usize,
    pub max_split: f64,
    pub rhat: Vec<f64>,
    pub bulk_ess: Vec<f64>,
    pub velocity_diagnostics: Option<MassBands>,
    pub mass_bands: Option<MassBands>,
    pub draws: Option<Vec<f64>>,
    pub width: usize,
}

fn quantile(sorted: &[f64], p: f64) -> f64 {
    let position = (sorted.len() - 1) as f64 * p;
    let i = position as usize;
    sorted[i] + position.fract() * (sorted[i + 1] - sorted[i])
}

fn summarize(series: &[f64]) -> Estimate {
    let mut sorted = series.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let median = quantile(&sorted, 0.5);
    let lo = quantile(&sorted, 0.16);
    let hi = quantile(&sorted, 0.84);
    for value in &mut sorted {
        *value = (*value - median).abs();
    }
    sorted.sort_unstable_by(f64::total_cmp);
    let scale = 6.0 * quantile(&sorted, 0.5);
    let mut center = median;
    if scale > 0.0 {
        let mut weight = 0.0;
        let mut offset = 0.0;
        for &value in series {
            let w = (1.0 - ((value - median) / scale).powi(2)).max(0.0).powi(2);
            weight += w;
            offset += w * (value - median);
        }
        center += offset / weight;
    }
    let origin = series[0];
    let mut frozen = false;
    let mut means = [0.0; SPLITS];
    for (chunk, mean) in series.chunks_exact(HALF).zip(&mut means) {
        frozen |= chunk.iter().all(|&v| v == chunk[0]);
        *mean = chunk.iter().map(|v| v - origin).sum::<f64>() / HALF as f64;
    }
    let average = means.iter().sum::<f64>() / SPLITS as f64;
    let mut total = 0.0;
    let mut within = 0.0;
    for (i, value) in series.iter().enumerate() {
        total += (value - origin - average).powi(2);
        within += (value - origin - means[i / HALF]).powi(2);
    }
    within /= (SPLITS * (HALF - 1)) as f64;
    let between = means.iter().map(|m| (m - average).powi(2)).sum::<f64>() / (SPLITS - 1) as f64;
    let split =
        (!frozen && within > 0.0).then(|| (1.0 - 1.0 / HALF as f64 + between / within).sqrt());
    Estimate {
        center,
        sd: (total / (DRAWS - 1) as f64).sqrt(),
        lo,
        hi,
        split,
    }
}

fn covariance(rows: &[f64], width: usize, bins: usize) -> Vec<f64> {
    let mut means = vec![0.0; bins];
    for row in rows.chunks_exact(width) {
        for i in 0..bins {
            means[i] += row[i] - rows[i];
        }
    }
    for m in &mut means {
        *m /= DRAWS as f64;
    }
    let mut matrix = vec![0.0; bins * bins];
    for row in rows.chunks_exact(width) {
        for i in 0..bins {
            let delta = row[i] - rows[i] - means[i];
            for j in 0..=i {
                matrix[i * bins + j] += delta * (row[j] - rows[j] - means[j]);
            }
        }
    }
    for i in 0..bins {
        for j in 0..=i {
            matrix[i * bins + j] /= (DRAWS - 1) as f64;
            matrix[j * bins + i] = matrix[i * bins + j];
        }
    }
    matrix
}

fn bands(radii: &[f64], rows: &[f64], width: usize, start: usize) -> MassBands {
    let mut negative = vec![false; DRAWS];
    let mut drop = vec![false; DRAWS];
    let mut negative_fraction = Vec::new();
    let mut drop_fraction = Vec::new();
    let mut quantiles = Vec::new();
    let fraction = |n: usize| n as f64 / DRAWS as f64;
    for col in start..start + radii.len() {
        let mut values = Vec::with_capacity(DRAWS);
        let (mut n, mut d) = (0, 0);
        for (i, row) in rows.chunks_exact(width).enumerate() {
            values.push(row[col]);
            if row[col] < -MASS_TOL {
                n += 1;
                negative[i] = true;
            }
            if col > start && row[col] - row[col - 1] < -MASS_TOL {
                d += 1;
                drop[i] = true;
            }
        }
        negative_fraction.push(fraction(n));
        if col > start {
            drop_fraction.push(fraction(d));
        }
        values.sort_unstable_by(f64::total_cmp);
        quantiles.push([0.16, 0.5, 0.84].map(|p| quantile(&values, p)));
    }
    MassBands {
        radii: radii.to_vec(),
        negative_fraction,
        drop_fraction,
        quantiles,
        any_negative_fraction: fraction(negative.iter().filter(|&&v| v).count()),
        any_drop_fraction: fraction(drop.iter().filter(|&&v| v).count()),
    }
}

impl Prepared {
    /// Sample four chains of 1,000 retained draws and report the active-parameter diagnostics.
    pub fn fit(&self, options: FitOptions<'_>) -> Result<Fit, Error> {
        let joint = options.velocities;
        if !joint
            && (options.fixed_depletion || options.physical_only || options.mass_radii.is_some())
        {
            return Err(Error::Invalid);
        }
        if let Some(r) = options.mass_radii {
            if !(1..=native::MAX_RADII).contains(&r.len())
                || r.iter().any(|&x| !x.is_finite() || x <= 1e-8 || x >= 20.0)
                || r.windows(2).any(|pair| pair[1] <= pair[0])
            {
                return Err(Error::Invalid);
            }
        }
        let mut flags = if self.fixed {
            0
        } else {
            native::FREE_CALIBRATION
        };
        if joint {
            flags |= native::VELOCITIES;
        }
        if options.exact_annuli {
            flags |= native::EXACT_ANNULI;
        }
        if options.fixed_depletion {
            flags |= FIXED_DEPLETION;
        }
        if options.physical_only {
            flags |= PHYSICAL_ONLY;
        }
        let width = self.width;
        let mut rows = vec![0.0; DRAWS * width];
        for (stream, chunk) in rows.chunks_exact_mut(KEEP * width).enumerate() {
            // The prepared buffer is immutable. Each call owns exactly one chain.
            check(unsafe {
                native::cmi_sample(
                    self.input.as_ptr(),
                    self.input.len() as i32,
                    flags,
                    SEEDS[stream],
                    stream as i32,
                    THIN,
                    chunk.as_mut_ptr(),
                    chunk.len() as i32,
                )
            })?;
        }
        let bins = self.parameters - EXTRA_PARAMETERS;
        let summary: Vec<_> = (0..width)
            .map(|i| summarize(&rows[i..].iter().step_by(width).copied().collect::<Vec<_>>()))
            .collect();
        let dynamics = if joint {
            3 - usize::from(options.fixed_depletion)
        } else {
            0
        };
        let mut max_split = 0.0_f64;
        let mut rhat = Vec::new();
        let mut bulk_ess = Vec::new();
        for i in (0..bins + dynamics).chain(
            bins + 3..if self.fixed {
                bins + 3
            } else {
                self.parameters
            },
        ) {
            let split = summary[i].split.ok_or(Error::Numeric)?;
            if !split.is_finite() || !summary[i].sd.is_finite() || !summary[i].center.is_finite() {
                return Err(Error::Numeric);
            }
            max_split = max_split.max(split);
            let series: Vec<_> = rows.chunks_exact(width).map(|r| r[i]).collect();
            let (rank, ess) = super::ranks::diagnostics(&series);
            rhat.push(rank);
            bulk_ess.push(ess);
        }
        let mass_bands = if let Some(grid) = options.mass_radii {
            let mut masses = Vec::with_capacity(DRAWS * grid.len());
            for row in rows.chunks_exact(width) {
                masses.extend(self.spherical_mass(&row[..self.parameters], grid)?.mass);
            }
            Some(bands(grid, &masses, grid.len(), 0))
        } else {
            None
        };
        let start = self.parameters + bins;
        let end = start + self.velocities.len();
        Ok(Fit {
            density: summary[..bins].to_vec(),
            covariance: covariance(&rows, width, bins),
            mass: summary[self.parameters..start].to_vec(),
            sphere: joint.then(|| summary[start..end].to_vec()),
            predicted: summary[end..if joint {
                width
            } else {
                width - self.velocities.len()
            }]
                .to_vec(),
            depletion: joint.then_some(summary[bins + 2]),
            parameters: rhat.len(),
            rhat,
            bulk_ess,
            max_split,
            velocity_diagnostics: joint.then(|| bands(&self.velocities, &rows, width, start)),
            mass_bands,
            draws: options.keep_draws.then_some(rows),
            width,
        })
    }
}

/// Fractional absolute convergence error and uncertainty relative to a known profile.
pub fn score(fit: &Fit, truth: &[f64]) -> Result<(f64, f64), Error> {
    if truth.len() != fit.density.len() || truth.iter().any(|&v| v < 0.0 || !v.is_finite()) {
        return Err(Error::Invalid);
    }
    let total = truth.iter().sum::<f64>();
    let error = fit
        .density
        .iter()
        .zip(truth)
        .map(|(e, t)| (e.center - t).abs())
        .sum::<f64>()
        / total;
    let width = fit.density.iter().map(|e| e.sd).sum::<f64>() / total;
    if total <= 0.0 || !total.is_finite() || !error.is_finite() || !width.is_finite() {
        return Err(Error::Invalid);
    }
    Ok((error, width))
}
