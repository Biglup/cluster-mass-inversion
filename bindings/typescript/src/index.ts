/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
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
const MAX_PROJECTION_BINS = 8192;
const NFW_DIAGNOSTICS = 8;
const MAX_VELOCITIES = 32;
const CALIBRATION_PARAMETERS = 4;
const DYNAMICAL_PARAMETERS = 3;
const MAX_PARAMETERS = MAX_BINS + CALIBRATION_PARAMETERS + DYNAMICAL_PARAMETERS;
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
  nfw_profile(radius: number, mass: number, concentration: number, rho: number): number;
  nfw_kappa(bins: number, mass: number, concentration: number, rho: number, sigma: number): number;
  compose_covariance(parameters: number, bins: number): number;
  fit_nfw(bins: number, rho: number, sigma: number): number;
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
  /** Sample covariance of the convergence draws in disk and annulus order. */
  covariance?: number[][];
  mass: Estimate[];
  sphere: Estimate[] | null;
  parameters: number;
  maxSplit: number;
  F: Estimate | null;
  predicted: Estimate[];
}

/** Physical density, enclosed mass and both characteristic radii of a spherical halo. */
export interface NfwProfile {
  density: number;
  enclosed_mass: number;
  radius_200c: number;
  scale_radius: number;
}

/** Critical densities in 1e14 h^2 solar masses per cubic Mpc and 1e14 h solar masses per square Mpc. */
export interface NfwGeometry {
  rhoCritical: number;
  sigmaCritical: number;
}

/** Reconstructed convergence and statistical covariance, with labels for wider parameter matrices. */
export interface Convergence {
  kappa: number[] | Float64Array;
  covariance: number[][];
  names?: string[];
}

/** Independent large-scale structure and intrinsic covariances in convergence squared. */
export interface CovarianceOptions {
  lss: number[][];
  intrinsic: number[][];
}

/** Conditional spherical fit, total covariance and diagnostics in radial order. */
export interface NfwFit {
  mass_200c: number;
  concentration_200c: number;
  radius_200c: number;
  kappa: Float64Array;
  covariance: number[][];
  whitened_residuals: Float64Array;
  chi2: number;
  dof: number;
  active_bounds: Pair;
  evaluations: number;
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
  const { log, log1p, pow, exp, expm1, atan, atanh, atan2, hypot, cos } = Math;

  const instance = await WebAssembly.instantiate(bytes, {
    env: {
      cmi_log: log,
      cmi_log1p: log1p,
      cmi_atan: atan,
      cmi_atanh: atanh,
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

/** Pool the retained chains and center each convergence column on its arithmetic mean. */
function sampleCovariance(draws: Float64Array, width: number, bins: number): number[][] {
  const means = new Float64Array(bins);
  const covariance = Array.from({ length: bins }, () => Array<number>(bins).fill(0));

  for (let row = 0; row < draws.length; row += width) {
    for (let i = 0; i < bins; i++) means[i] += draws[row + i] / TOTAL_DRAWS;
  }

  for (let row = 0; row < draws.length; row += width) {
    for (let i = 0; i < bins; i++) {
      const delta = draws[row + i] - means[i];
      for (let j = 0; j <= i; j++) covariance[i][j] += delta * (draws[row + j] - means[j]);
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
    covariance: sampleCovariance(draws, width, bins),
    mass: summary.slice(parameters, sphericalStart),
    sphere: joint ? summary.slice(sphericalStart, channelStart) : null,
    parameters: active.length,
    maxSplit: Math.max(...active.map((estimate) => estimate.split as number)),
    F: joint ? summary[bins + DYNAMICAL_PARAMETERS - 1] : null,
    predicted: summary.slice(channelStart, joint ? width : width - velocities),
  };
}

/** Copy a bounded vector without coercing strings, missing values or sparse entries to numbers. */
function vector(values: number[] | Float64Array, limit: number): number[] {
  if (
    (!Array.isArray(values) && !(values instanceof Float64Array)) ||
    !values.length || values.length > limit
  ) {
    throw new RangeError('Invalid vector dimensions');
  }

  const copy = Array.from({ length: values.length }, (_, i) => values[i]);
  if (!copy.every(Number.isFinite)) throw new RangeError('Expected finite numbers');
  return copy;
}

/** Append one complete square matrix in row-major order. */
function appendMatrix(input: number[], matrix: number[][], size: number): void {
  if (!Array.isArray(matrix) || matrix.length !== size) throw new RangeError('Expected square covariance');

  for (let i = 0; i < size; i++) {
    const values = vector(matrix[i], size);
    if (values.length !== size) throw new RangeError('Incomplete covariance row');
    input.push(...values);
  }
}

/** Require an unambiguous leading convergence block for a named statistical covariance. */
function checkLabels(names: string[], bins: number, parameters: number): void {
  if (!Array.isArray(names) || names.length !== parameters || new Set(names).size !== parameters) {
    throw new RangeError('Expected one distinct label per parameter');
  }

  for (const [index, name] of names.entries()) {
    if (
      typeof name !== 'string' ||
      (index < bins && name !== 'kappa_' + index) ||
      (index >= bins && name.startsWith('kappa_') && name !== 'kappa_ext')
    ) {
      throw new RangeError('Check convergence labels and covariance order');
    }
  }
}

/** Combine independent scatter terms with the measured convergence block in the native core. */
async function prepareConvergence(result: Fit | Convergence, options: CovarianceOptions) {
  const measured = 'kappa' in result ? result.kappa : result.density.map((bin) => bin.center);
  const observed = vector(measured, MAX_BINS);
  const bins = observed.length;

  const statistical = result.covariance;
  if (!Array.isArray(statistical) || statistical.length < bins || statistical.length > MAX_PARAMETERS) {
    throw new RangeError('Expected statistical covariance for every convergence bin');
  }

  const parameters = statistical.length;
  if (observed.some((value) => value < 0 || value > 5)) throw new RangeError('Invalid convergence');
  if ('names' in result && result.names !== undefined) {
    checkLabels(result.names, bins, parameters);
  } else if (parameters !== bins) {
    throw new RangeError('Expected labels for a wider parameter covariance');
  }

  const input: number[] = [];
  appendMatrix(input, statistical, parameters);
  appendMatrix(input, options.lss, bins);
  appendMatrix(input, options.intrinsic, bins);

  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.compose_covariance(parameters, bins));

  const total = new Float64Array(lib.memory.buffer, lib.draw_buffer(), bins * bins);
  const covariance = Array.from({ length: bins }, (_, i) =>
    Array.from(total.subarray(i * bins, (i + 1) * bins)),
  );

  return { lib, observed, covariance };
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

/** Evaluate a spherical halo at a physical radius in Mpc/h with mass in 1e14 solar masses/h. */
export async function nfwProfile(
  radius: number,
  mass: number,
  concentration: number,
  { rhoCritical }: Pick<NfwGeometry, 'rhoCritical'>,
): Promise<NfwProfile> {
  if (![radius, mass, concentration, rhoCritical].every(Number.isFinite)) {
    throw new RangeError('Invalid halo parameters');
  }

  const lib = await instantiate();
  check(lib.nfw_profile(radius, mass, concentration, rhoCritical));
  const [density, enclosed_mass, radius_200c, scale_radius] = new Float64Array(
    lib.memory.buffer, lib.draw_buffer(), 4,
  );

  return { density, enclosed_mass, radius_200c, scale_radius };
}

/** Return disk and annular mean convergence for increasing physical outer radii in Mpc/h. */
export async function nfwKappa(
  edges: number[],
  mass: number,
  concentration: number,
  { rhoCritical, sigmaCritical }: NfwGeometry,
): Promise<Float64Array> {
  const input = vector(edges, MAX_PROJECTION_BINS);
  if (![mass, concentration, rhoCritical, sigmaCritical].every(Number.isFinite)) {
    throw new RangeError('Invalid halo parameters');
  }

  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.nfw_kappa(input.length, mass, concentration, rhoCritical, sigmaCritical));

  return new Float64Array(lib.memory.buffer, lib.draw_buffer(), input.length).slice();
}

/** Add both supplied scatter terms to the statistical convergence covariance. */
export async function composeCovariance(
  result: Fit | Convergence,
  options: CovarianceOptions,
): Promise<number[][]> {
  return (await prepareConvergence(result, options)).covariance;
}

/** Fit a bounded spherical halo to at least three bins with fixed positive definite covariance. */
export async function fitNfw(
  result: Fit | Convergence,
  edges: number[],
  options: NfwGeometry & CovarianceOptions,
): Promise<NfwFit> {
  const radii = vector(edges, MAX_BINS);
  const bins = radii.length;
  const { rhoCritical, sigmaCritical } = options;
  if (bins < 3 || ![rhoCritical, sigmaCritical].every(Number.isFinite)) {
    throw new RangeError('Invalid halo geometry');
  }

  const { lib, observed, covariance } = await prepareConvergence(result, options);
  if (observed.length !== bins) throw new RangeError('Expected one measurement per bin');

  const input = [...radii, ...observed, ...covariance.flat()];
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.fit_nfw(bins, rhoCritical, sigmaCritical));

  const output = new Float64Array(lib.memory.buffer, lib.draw_buffer(), NFW_DIAGNOSTICS + 2 * bins);
  const [mass_200c, concentration_200c, radius_200c, chi2, dof, evaluations, mass, concentration] = output;

  return {
    mass_200c, concentration_200c, radius_200c, chi2, dof, evaluations,
    active_bounds: [mass, concentration],
    kappa: output.slice(NFW_DIAGNOSTICS, NFW_DIAGNOSTICS + bins),
    whitened_residuals: output.slice(NFW_DIAGNOSTICS + bins),
    covariance,
  };
}
