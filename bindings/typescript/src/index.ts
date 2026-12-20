/**
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

/* INCLUDES ******************************************************************/

import { wasm } from './wasm.js';

/* CONSTANTS *****************************************************************/

const VELOCITIES = 1;
const FREE_CALIBRATION = 2;
const EXACT_ANNULI = 4;
const MAX_BINS = 64;
const MAX_VELOCITIES = 32;
const CALIBRATION_PARAMETERS = 4;
const DYNAMICAL_PARAMETERS = 3;
const PROJECTION_SCATTER = 0.2;
const SEEDS = [19321, 53239, 81929, 114283];
const THINNING = 24;
const DRAWS_PER_CHAIN = 1000;
const TOTAL_DRAWS = SEEDS.length * DRAWS_PER_CHAIN;
const SPLITS_PER_CHAIN = 2;
const SPLIT_LENGTH = DRAWS_PER_CHAIN / SPLITS_PER_CHAIN;
const SPLIT_COUNT = SEEDS.length * SPLITS_PER_CHAIN;
const BIWEIGHT_TUNING = 6;
const PROFILE_FIELDS = [
  'aperture',
  'shear',
  'counts',
  'amplitude',
  'source',
  'edges',
  'velocity_radii',
  'kind',
  'calibration',
  'fg',
  'sigma',
];

/* TYPES *********************************************************************/

/** A measurement and its standard error, or a calibration interval. */
export type Pair = [number, number];

/** Calibrated radial data in physical profile units with final measurement errors. */
export interface Profile {
  kind: 'synthetic' | 'observed';
  source: string;
  edges: number[];
  velocity_radii: number[];
  sigma: number;
  fg: number;
  fixed?: boolean;
  calibration: Pair[];
  aperture: Pair[];
  shear: Pair[];
  counts: Pair[];
  amplitude: Pair[];
}

/** Select exact lensing areas in place of the default discrete estimator. */
export interface AnnularOptions {
  exactAnnuli?: boolean;
}

/** Buffers and calls exported by one instance of the WebAssembly bridge. */
interface Core {
  memory: WebAssembly.Memory;
  input_buffer(): number;
  distances(z: number, omegaM: number): number;
  calibrate(lens: number, count: number, omegaM: number, reference: number): number;
  draw_buffer(): number;
  parameter_buffer(): number;
  prepare(length: number): number;
  projected(count: number, flags: number): number;
  solve(flags: number, seed: number, stream: number, thin: number): number;
}

/** Prepared input and dimensions of one native prediction or sample row. */
interface Prepared {
  lib: Core;
  width: number;
  bins: number;
  velocities: number;
  parameters: number;
}

/** Marginal location, standard deviation, central interval and unranked split statistic. */
export interface Estimate {
  center: number;
  sd: number;
  lo: number;
  hi: number;
  split: number | null;
}

/** Posterior summaries for one choice of likelihood channels. */
export interface Fit {
  density: Estimate[];
  mass: Estimate[];
  sphere: Estimate[] | null;
  parameters: number;
  maxSplit: number;
  F: Estimate | null;
  predicted: Estimate[];
}

/** Both distances are in Mpc/h. Critical density is in 1e14 h^2 solar masses per cubic Mpc. */
export interface Distances {
  comoving: number;
  angular_diameter: number;
  rho_critical: number;
}

/** Source moments and critical surface density in 1e14 h solar masses per square Mpc. */
export interface Calibration {
  sigma_critical: number;
  beta_reference: number;
  beta: number;
  beta2: number;
  w: number;
  w2: number;
  fg: number;
}

/* INTERNAL FUNCTIONS ********************************************************/

/** Translate a native error code into an exception. */
function check(status: number): void {
  if (status !== 0) throw new RangeError('C core rejected call, status ' + status);
}

/** Require the complete profile and reject unsupported fields. */
function checkFields(profile: Profile): void {
  if (
    PROFILE_FIELDS.some((key) => !Object.prototype.hasOwnProperty.call(profile, key)) ||
    Object.keys(profile).some((key) => !PROFILE_FIELDS.includes(key) && key !== 'fixed') ||
    !['synthetic', 'observed'].includes(profile.kind) ||
    !profile.source.trim() ||
    (profile.fixed !== undefined && typeof profile.fixed !== 'boolean')
  ) {
    throw new TypeError('Unexpected profile fields or missing provenance');
  }
}

/** Match the two weak channels to the annuli outside the aperture measurements. */
function checkDimensions(profile: Profile): void {
  const bins = profile.edges.length;
  const velocities = profile.velocity_radii.length;
  const weakAnnuli = bins - profile.aperture.length - 1;
  if (
    bins > MAX_BINS ||
    velocities > MAX_VELOCITIES ||
    profile.calibration.length !== CALIBRATION_PARAMETERS ||
    profile.amplitude.length !== velocities ||
    profile.shear.length !== weakAnnuli ||
    profile.counts.length !== weakAnnuli
  ) {
    throw new RangeError('Mismatched profile dimensions');
  }
}

/** Pack the compact native input with measurements followed by their errors. */
function encode(profile: Profile): number[] {
  checkFields(profile);
  checkDimensions(profile);
  const rows = [...profile.aperture, ...profile.shear, ...profile.counts, ...profile.amplitude];
  if ([...profile.calibration, ...rows].some((pair) => !Array.isArray(pair) || pair.length !== 2)) {
    throw new TypeError('Expected pairs');
  }
  const data = [
    profile.edges.length,
    profile.aperture.length,
    profile.velocity_radii.length,
    profile.sigma,
    profile.fg,
    ...profile.edges,
    ...profile.calibration.flat(),
    ...rows.map(([value]) => value),
    ...rows.map(([, error]) => error),
    ...profile.velocity_radii,
  ];
  if (!data.every(Number.isFinite)) throw new RangeError('Invalid profile numbers');
  return data;
}

/** Combine calibration and annular options before selecting likelihood channels. */
function modelFlags(profile: Profile, options: AnnularOptions): number {
  if (
    !options ||
    typeof options !== 'object' ||
    Array.isArray(options) ||
    Object.keys(options).some((key) => key !== 'exactAnnuli') ||
    (options.exactAnnuli !== undefined && typeof options.exactAnnuli !== 'boolean')
  ) {
    throw new TypeError('Expected a boolean exactAnnuli option');
  }
  return (profile.fixed ? 0 : FREE_CALIBRATION) | (options.exactAnnuli ? EXACT_ANNULI : 0);
}

/** Instantiate the C library with independent input and output buffers. */
async function instantiate(): Promise<Core> {
  const bytes = Uint8Array.from(atob(wasm), (c) => c.charCodeAt(0));
  const { log, pow, exp, expm1, atan2, hypot, cos } = Math;
  const instance = await WebAssembly.instantiate(bytes, {
    env: {
      cmi_log: log,
      cmi_pow: pow,
      cmi_exp: exp,
      cmi_expm1: expm1,
      cmi_atan2: atan2,
      cmi_hypot: hypot,
      cmi_cos: cos,
    },
  });
  return instance.instance.exports as unknown as Core;
}

/** Expand a calibrated profile and count parameters, masses and predicted observations. */
async function prepare(profile: Profile): Promise<Prepared> {
  const input = encode(profile);
  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.prepare(input.length));
  const [bins, apertures, velocities] = input;
  const parameters = bins + DYNAMICAL_PARAMETERS + CALIBRATION_PARAMETERS;
  const observations = apertures + 2 * (bins - apertures - 1) + velocities;
  const width = parameters + bins + velocities + observations;
  return { lib, width, bins, velocities, parameters };
}

/** Interpolate between adjacent order statistics for an interior probability. */
function quantile(sorted: Float64Array, probability: number): number {
  const position = probability * (sorted.length - 1);
  const lower = Math.floor(position);
  return sorted[lower] + (position - lower) * (sorted[lower + 1] - sorted[lower]);
}

/** Estimate biweight location with unit scale for zero median absolute deviation. */
function biweight(series: Float64Array, median: number): number {
  const deviation = series.map((value) => Math.abs(value - median)).sort();
  const scale = BIWEIGHT_TUNING * (quantile(deviation, 0.5) || 1);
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
  let average = 0;
  for (let index = 0; index < series.length; index++) {
    average += series[index] / series.length;
    means[Math.floor(index / SPLIT_LENGTH)] += series[index] / SPLIT_LENGTH;
  }
  let total = 0;
  let within = 0;
  let between = 0;
  for (let index = 0; index < series.length; index++) {
    total += (series[index] - average) ** 2;
    within += (series[index] - means[Math.floor(index / SPLIT_LENGTH)]) ** 2;
  }
  for (const mean of means) between += (mean - average) ** 2;
  const withinVariance = within / (SPLIT_COUNT * (SPLIT_LENGTH - 1));
  const betweenVariance = between / (SPLIT_COUNT - 1);
  const split = within > 0
    ? Math.sqrt((SPLIT_LENGTH - 1) / SPLIT_LENGTH + betweenVariance / withinVariance)
    : null;
  return { sd: Math.sqrt(total / (series.length - 1)), split };
}

/** Summarize a column while retaining chain order for the split calculation. */
function summarize(draws: Float64Array, width: number, column: number): Estimate {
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

/** Retain each chain before the next native call reuses the output buffer. */
function sample(input: Prepared, flags: number, tick: (done: number) => void): Float64Array {
  const { lib, width } = input;
  const draws = new Float64Array(TOTAL_DRAWS * width);
  const chainLength = DRAWS_PER_CHAIN * width;
  const completed = flags & VELOCITIES ? SEEDS.length : 0;
  for (const [stream, seed] of SEEDS.entries()) {
    check(lib.solve(flags, seed, stream, THINNING));
    const chain = new Float64Array(lib.memory.buffer, lib.draw_buffer(), chainLength);
    draws.set(chain, stream * chainLength);
    tick(completed + stream + 1);
  }
  return draws;
}

/** Exclude fixed and inactive parameters from the convergence check. */
function activeParameters(summary: Estimate[], input: Prepared, flags: number): Estimate[] {
  const calibration = input.bins + DYNAMICAL_PARAMETERS;
  const active = summary.slice(0, flags & VELOCITIES ? calibration : input.bins);
  if (flags & FREE_CALIBRATION) active.push(...summary.slice(calibration, input.parameters));
  for (const estimate of active) {
    if (![estimate.center, estimate.sd, estimate.split].every(Number.isFinite)) {
      throw new Error('Invalid or constant sampled parameter');
    }
  }
  return active;
}

/** Select masses and predicted channels for one likelihood. */
function run(input: Prepared, flags: number, tick: (done: number) => void): Fit {
  const { width, bins, velocities, parameters } = input;
  const draws = sample(input, flags, tick);
  const summary = Array.from({ length: width }, (_, column) => summarize(draws, width, column));
  const active = activeParameters(summary, input, flags);
  const joint = (flags & VELOCITIES) !== 0;
  const sphericalStart = parameters + bins;
  const channelStart = sphericalStart + velocities;
  return {
    density: summary.slice(0, bins),
    mass: summary.slice(parameters, sphericalStart),
    sphere: joint ? summary.slice(sphericalStart, channelStart) : null,
    parameters: active.length,
    maxSplit: Math.max(...active.map((estimate) => estimate.split as number)),
    F: joint ? summary[bins + DYNAMICAL_PARAMETERS - 1] : null,
    predicted: summary.slice(channelStart, joint ? width : width - velocities),
  };
}

/* PUBLIC FUNCTIONS **********************************************************/

/** Evaluate flat matter and Lambda geometry at a redshift between 0 and 20000. */
export async function distances(z: number, omegaM = 0.3089): Promise<Distances> {
  if (![z, omegaM].every(Number.isFinite)) throw new RangeError('Invalid cosmology');
  const lib = await instantiate();
  check(lib.distances(z, omegaM));
  const [comoving, angular_diameter, rho_critical] = new Float64Array(
    lib.memory.buffer, lib.draw_buffer(), 3,
  );
  return { comoving, angular_diameter, rho_critical };
}

/** Average up to 4096 weighted bins including foregrounds. The reference is a finite source plane. */
export async function calibrate(
  lens: number,
  redshifts: number[],
  weights: number[],
  omegaM = 0.3089,
  reference = 20000,
): Promise<Calibration> {
  const count = redshifts.length;
  if (!count || count > 4096 || count !== weights.length) {
    throw new RangeError('Check source population dimensions');
  }
  const input = [...redshifts, ...weights];
  if (![lens, omegaM, reference, ...input].every(Number.isFinite)) {
    throw new RangeError('Invalid lens or source population');
  }
  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.calibrate(lens, count, omegaM, reference));
  const [sigma_critical, beta_reference, beta, beta2, w, w2, fg] = new Float64Array(
    lib.memory.buffer, lib.draw_buffer(), 7,
  );
  return { sigma_critical, beta_reference, beta, beta2, w, w2, fg };
}

/** Return the final velocity error in km/s, adding 20% of the amplitude if absent. */
export function velocityError(amplitude: number, error: number, includesProjection: boolean): number {
  if (typeof includesProjection !== 'boolean') throw new TypeError('Specify includesProjection');
  if (![amplitude, error].every(Number.isFinite) || amplitude < 0 || error <= 0) {
    throw new RangeError('Check velocity amplitude and standard error');
  }
  const total = includesProjection ? error : Math.hypot(error, PROJECTION_SCATTER * amplitude);
  if (!Number.isFinite(total)) throw new RangeError('Nonfinite velocity uncertainty');
  return total;
}

/** Return a copy of one forward row, with discrete annular lensing by default. */
export async function predict(
  profile: Profile,
  parameters: number[],
  velocities = true,
  options: AnnularOptions = {},
): Promise<Float64Array> {
  const flags = modelFlags(profile, options) | (velocities ? VELOCITIES : 0);
  const { lib, width, parameters: count } = await prepare(profile);
  if (parameters.length !== count || !parameters.every(Number.isFinite)) {
    throw new RangeError('Invalid parameters');
  }
  new Float64Array(lib.memory.buffer, lib.parameter_buffer(), count).set(parameters);
  check(lib.projected(count, flags));
  return new Float64Array(lib.memory.buffer, lib.draw_buffer(), width).slice();
}

/** Fit both likelihoods with the same annular convention. Report each completed chain. */
export async function fit(
  profile: Profile,
  tick: (done: number) => void = () => {},
  options: AnnularOptions = {},
): Promise<{ lens: Fit; joint: Fit }> {
  const flags = modelFlags(profile, options);
  const input = await prepare(profile);
  return { lens: run(input, flags, tick), joint: run(input, flags | VELOCITIES, tick) };
}
