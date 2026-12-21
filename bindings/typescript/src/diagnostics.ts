/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

/* INCLUDES ******************************************************************/

import type { Estimate, MassBands } from './index.js';

/* CONSTANTS *****************************************************************/

export const SEEDS = [19321, 53239, 81929, 114283];
export const DRAWS_PER_CHAIN = 1000;
export const TOTAL_DRAWS = SEEDS.length * DRAWS_PER_CHAIN;
export const MASS_TOLERANCE = 1e-9;
const SPLITS_PER_CHAIN = 2;
const SPLIT_LENGTH = DRAWS_PER_CHAIN / SPLITS_PER_CHAIN;
const SPLIT_COUNT = SEEDS.length * SPLITS_PER_CHAIN;
const BIWEIGHT_TUNING = 6;

/* INTERNAL FUNCTIONS ********************************************************/

/** Interpolate between adjacent order statistics for an interior probability. */
function quantile(sorted: Float64Array, probability: number): number {
  const position = probability * (sorted.length - 1);
  const lower = Math.floor(position);

  return sorted[lower] + (position - lower) * (sorted[lower + 1] - sorted[lower]);
}

/** Use the median when the median absolute deviation vanishes. */
function biweight(series: Float64Array, median: number): number {
  const deviation = series.map((value) => Math.abs(value - median)).sort();
  const scale = BIWEIGHT_TUNING * quantile(deviation, 0.5);
  if (scale === 0) return median;

  let totalWeight = 0;
  let offset = 0;

  for (const value of series) {
    const distance = (value - median) / scale;
    const weight = Math.max(0, 1 - distance * distance) ** 2;

    totalWeight += weight;
    offset += weight * (value - median);
  }

  return median + offset / totalWeight;
}

/** Compute sample spread and the split statistic directly on unranked draws. */
function dispersion(series: Float64Array) {
  const means = new Float64Array(SPLIT_COUNT);
  const origin = series[0];
  let average = 0;
  let frozen = false;

  for (let chain = 0; chain < SPLIT_COUNT; chain++) {
    const start = chain * SPLIT_LENGTH;
    let varying = false;
    for (let i = start; i < start + SPLIT_LENGTH; i++) {
      if (series[i] !== series[start]) varying = true;
      means[chain] += series[i] - origin;
    }
    if (!varying) frozen = true;
    means[chain] /= SPLIT_LENGTH;
    average += means[chain];
  }
  average /= SPLIT_COUNT;

  let total = 0;
  let within = 0;
  let between = 0;

  for (let index = 0; index < series.length; index++) {
    const offset = series[index] - origin;
    total += (offset - average) ** 2;
    within += (offset - means[Math.floor(index / SPLIT_LENGTH)]) ** 2;
  }

  for (const mean of means) between += (mean - average) ** 2;

  const withinVariance = within / (SPLIT_COUNT * (SPLIT_LENGTH - 1));
  const betweenVariance = between / (SPLIT_COUNT - 1);
  const split = !frozen && within > 0
    ? Math.sqrt((SPLIT_LENGTH - 1) / SPLIT_LENGTH + betweenVariance / withinVariance)
    : null;

  return { sd: Math.sqrt(total / (series.length - 1)), split };
}

/* PUBLIC FUNCTIONS **********************************************************/

/** Summarize a column while retaining chain order for the split calculation. */
export function summarize(draws: Float64Array, width: number, column: number): Estimate {
  const series = Float64Array.from({ length: TOTAL_DRAWS }, (_, row) => draws[width * row + column]);
  const sorted = series.slice().sort();
  const { sd, split } = dispersion(series);

  return {
    center: biweight(series, quantile(sorted, 0.5)),
    sd,
    lo: quantile(sorted, 0.16),
    hi: quantile(sorted, 0.84),
    split,
  };
}

/** Pool the retained chains and center each convergence column on its arithmetic mean. */
export function sampleCovariance(draws: Float64Array, width: number, bins: number): number[][] {
  const means = new Float64Array(bins);
  const covariance = Array.from({ length: bins }, () => Array<number>(bins).fill(0));

  for (let row = 0; row < draws.length; row += width) {
    for (let i = 0; i < bins; i++) means[i] += draws[row + i] - draws[i];
  }

  for (let i = 0; i < bins; i++) means[i] /= TOTAL_DRAWS;

  for (let row = 0; row < draws.length; row += width) {
    for (let i = 0; i < bins; i++) {
      const delta = draws[row + i] - draws[i] - means[i];
      for (let j = 0; j <= i; j++) covariance[i][j] += delta * (draws[row + j] - draws[j] - means[j]);
    }
  }

  for (let i = 0; i < bins; i++) {
    for (let j = 0; j <= i; j++) {
      covariance[i][j] /= TOTAL_DRAWS - 1;
      covariance[j][i] = covariance[i][j];
    }
  }

  return covariance;
}

/** Count signs on each original row before sorting marginal mass samples. */
export function massBands(
  radii: number[],
  draws: Float64Array,
  width: number,
  start: number,
): MassBands {
  const negative = new Uint8Array(TOTAL_DRAWS);
  const drops = new Uint8Array(TOTAL_DRAWS);
  const negative_fraction: number[] = [];
  const drop_fraction: number[] = [];
  const quantiles: MassBands['quantiles'] = [];
  const series = new Float64Array(TOTAL_DRAWS);

  for (let column = 0; column < radii.length; column++) {
    let negativeCount = 0;
    let dropCount = 0;

    for (let row = 0; row < TOTAL_DRAWS; row++) {
      const index = row * width + start + column;
      series[row] = draws[index];
      if (series[row] < -MASS_TOLERANCE) {
        negative[row] = 1;
        negativeCount++;
      }
      if (column > 0 && series[row] - draws[index - 1] < -MASS_TOLERANCE) {
        drops[row] = 1;
        dropCount++;
      }
    }

    negative_fraction.push(negativeCount / TOTAL_DRAWS);
    if (column > 0) drop_fraction.push(dropCount / TOTAL_DRAWS);
    series.sort();
    quantiles.push([quantile(series, 0.16), quantile(series, 0.5), quantile(series, 0.84)]);
  }

  return {
    radii, quantiles, negative_fraction, drop_fraction,
    any_negative_fraction: negative.reduce((sum, flag) => sum + flag, 0) / TOTAL_DRAWS,
    any_drop_fraction: drops.reduce((sum, flag) => sum + flag, 0) / TOTAL_DRAWS,
  };
}
/* RANK DIAGNOSTICS **********************************************************/

// All possible Blom scores are inside [-4,4]. Evaluate the positive series for
// the Gaussian integral, then bisect and cache each distinct half-integer rank.
const scores = new Map<number, number>();
function normalScore(twiceRank: number): number {
  const cached = scores.get(twiceRank);
  if (cached !== undefined) return cached;
  const target = (twiceRank / 2 - 0.375) / (TOTAL_DRAWS + 0.25) - 0.5;
  let low = 0;
  let high = 4;
  for (let i = 0; i < 46; i++) {
    const x = (low + high) / 2;
    let term = x;
    let sum = x;
    for (let odd = 3; odd <= 97; odd += 2) {
      term *= x * x / odd;
      sum += term;
      if (term < Number.EPSILON * sum) break;
    }
    const area = sum * Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI);
    if (area < Math.abs(target)) low = x;
    else high = x;
  }
  const score = Math.sign(target) * low;
  scores.set(twiceRank, score);
  return score;
}

function rankVariance(values: Float64Array) {
  const order = Array.from(values.keys()).sort((a, b) => values[a] - values[b]);
  const centered = new Float64Array(TOTAL_DRAWS);
  const means = new Float64Array(SPLIT_COUNT);
  for (let first = 0; first < TOTAL_DRAWS;) {
    let end = first + 1;
    while (end < TOTAL_DRAWS && values[order[end]] === values[order[first]]) end++;
    const score = normalScore(first + end + 1);
    for (let i = first; i < end; i++) centered[order[i]] = score;
    first = end;
  }
  for (let i = 0; i < TOTAL_DRAWS; i++) means[Math.floor(i / SPLIT_LENGTH)] += centered[i];
  for (let i = 0; i < SPLIT_COUNT; i++) means[i] /= SPLIT_LENGTH;
  const avg = means.reduce((a, b) => a + b) / SPLIT_COUNT;
  const between = means.reduce((sum, mean) => sum + (mean - avg) ** 2, 0) / (SPLIT_COUNT - 1);
  let within = 0;
  for (let i = 0; i < TOTAL_DRAWS; i++) {
    centered[i] -= means[Math.floor(i / SPLIT_LENGTH)];
    within += centered[i] ** 2;
  }
  within /= SPLIT_COUNT * (SPLIT_LENGTH - 1);
  const pooled = within * (SPLIT_LENGTH - 1) / SPLIT_LENGTH + between;
  return { centered, within, pooled, rhat: pooled === 0 ? 1 : Math.sqrt(pooled / within) };
}

/** Rank-normalized and folded split R-hat, plus initial monotone sequence bulk ESS. */
export function rankDiagnostics(draws: Float64Array, width: number, column: number) {
  const values = Float64Array.from({ length: TOTAL_DRAWS }, (_, row) => draws[row * width + column]);
  const { centered, within, pooled, rhat } = rankVariance(values);
  if (pooled === 0) return { rhat: 1, bulkEss: 0 };
  const median = quantile(values.slice().sort(), 0.5);
  const folded = rankVariance(values.map(value => Math.abs(value - median)));
  const correlation = (lag: number) => {
    if (!lag) return 1;
    let sum = 0;
    for (let start = 0; start < TOTAL_DRAWS; start += SPLIT_LENGTH) {
      for (let i = start; i < start + SPLIT_LENGTH - lag; i++) sum += centered[i] * centered[i + lag];
    }
    return 1 - (within - sum / TOTAL_DRAWS) / pooled;
  };
  let previous = Infinity;
  let total = 0;
  for (let lag = 0; lag < SPLIT_LENGTH; lag += 2) {
    previous = Math.min(previous, correlation(lag) + correlation(lag + 1));
    if (previous <= 0) break;
    total += previous;
  }
  return { rhat: Math.max(rhat, folded.rhat), bulkEss: TOTAL_DRAWS / Math.max(1, 2 * total - 1) };
}
