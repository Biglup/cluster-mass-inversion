/**
 * @author Angel Castillo <angel.castillob@protonmail.com>
 * Copyright 2026 Biglup Labs
 * SPDX-License-Identifier: Apache-2.0
 */

/* INCLUDES ******************************************************************/

import {
  DRAWS_PER_CHAIN, MASS_TOLERANCE, SEEDS, TOTAL_DRAWS, massBands, sampleCovariance, summarize, rankDiagnostics,
} from './diagnostics.js';
import { wasm } from './wasm.js';

/* CONSTANTS *****************************************************************/

const VELOCITIES = 1;
const FREE_CALIBRATION = 2;
const EXACT_ANNULI = 4;
const FIXED_DEPLETION = 8;
const PHYSICAL_ONLY = 16;
const MAX_BINS = 64;
const MAX_PROJECTION_BINS = 8192;
const NFW_DIAGNOSTICS = 8;
const MAX_VELOCITIES = 32;
const MAX_RADII = 1024;
const CALIBRATION_PARAMETERS = 4;
const DYNAMICAL_PARAMETERS = 3;
const MAX_PARAMETERS = MAX_BINS + CALIBRATION_PARAMETERS + DYNAMICAL_PARAMETERS;
const PROJECTION_SCATTER = 0.2;
const THINNING = 24;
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

/** Optional restrictions on the dynamical fit. The lensing branch is unchanged. */
export interface FitOptions extends AnnularOptions {
  /** Keep dynamical positivity checks while omitting velocity residuals. */
  physicalOnly?: boolean;
  /** Hold the depletion factor at seven. */
  fixedDepletion?: boolean;
  /** Request signed mass bands on an independent grid in Mpc/h. */
  massRadii?: number[] | Float64Array;
  /** Retain all four chains of prediction rows in native column order. */
  keepDraws?: boolean;
}

/** Buffers and calls exported by one instance of the WebAssembly bridge. */
interface Core {
  memory: WebAssembly.Memory;
  input_buffer(): number;
  distances(z: number, omegaM: number): number;
  calibrate(lens: number, count: number, omegaM: number, reference: number): number;
  scatter_buffer(): number;
  lss_covariance(bins: number, samples: number, innerBins: number): number;
  intrinsic_covariance(bins: number, fraction: number): number;
  nfw_profile(radius: number, mass: number, concentration: number, rho: number): number;
  nfw_kappa(bins: number, mass: number, concentration: number, rho: number, sigma: number): number;
  compose_covariance(parameters: number, bins: number): number;
  fit_nfw(bins: number, rho: number, sigma: number): number;
  nfw_posterior(bins: number, rho: number, sigma: number, gridSize: number): number;
  draw_buffer(): number;
  parameter_buffer(): number;
  prepare(length: number): number;
  projected(count: number, flags: number): number;
  radius_buffer(): number;
  evaluate_spherical(count: number, size: number): number;
  solve(flags: number, seed: number, stream: number, thin: number): number;
}

/** Prepared input and dimensions of one native prediction or sample row. */
interface Prepared {
  lib: Core;
  width: number;
  bins: number;
  velocities: number;
  velocityRadii: number[];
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

/** Signed enclosed and adjacent shell masses in 10^14 solar masses/h. */
export interface SphericalMass {
  radii: number[];
  mass: number[];
  shell_mass: number[];
  negative_mass: boolean[];
  drop: boolean[];
}

/** Marginal 16th, 50th and 84th percentiles and fractions of affected joint draws. */
export interface MassBands {
  radii: number[];
  quantiles: [number, number, number][];
  negative_fraction: number[];
  drop_fraction: number[];
  any_negative_fraction: number;
  any_drop_fraction: number;
}

/** Posterior summaries for one choice of likelihood channels. */
export interface Fit {
  /** Only present when requested. Each chain has 1000 rows of the given width. */
  draws?: Float64Array;
  width?: number;
  density: Estimate[];
  /** Sample covariance of the convergence draws in disk and annulus order. */
  covariance?: number[][];
  mass: Estimate[];
  sphere: Estimate[] | null;
  velocity_diagnostics?: MassBands | null;
  mass_bands?: MassBands | null;
  parameters: number;
  maxSplit: number;
  /** Active parameter diagnostics in native column order. */
  rhat: number[];
  bulkEss: number[];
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

/** Weighted 16th, 50th and 84th percentiles of one halo quantity. */
export type NfwInterval = [number, number, number];

/** Marginal intervals, pointwise mass bands and joint probabilities on a log-uniform grid. */
export interface NfwPosterior {
  mass_200c: NfwInterval;
  concentration_200c: NfwInterval;
  radius_200c: NfwInterval;
  mass_500c: NfwInterval;
  radius_500c: NfwInterval;
  enclosed_mass: NfwInterval[];
  projected_mass: NfwInterval[];
  covariance: number[][];
  /** Flattened mass by concentration matrix in row-major order. */
  weights: Float64Array;
  grid_size: number;
  log_normalization: number;
  effective_cells: number;
  peak_fraction: number;
  edge_probability: number[];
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
    typeof profile.source !== 'string' ||
    !profile.source.trim() ||
    (profile.fixed !== undefined && typeof profile.fixed !== 'boolean')
  ) {
    throw new TypeError('Unexpected profile fields or missing provenance');
  }
}

/** Match the two weak channels to the annuli outside the aperture measurements. */
function checkDimensions(profile: Profile): void {
  const channels = [profile.calibration, profile.aperture, profile.shear, profile.counts, profile.amplitude];
  if (!channels.every(Array.isArray)) throw new TypeError('Expected arrays of pairs');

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
    ...vector(profile.edges, MAX_BINS),
    ...profile.calibration.flat(),
    ...rows.map(([value]) => value),
    ...rows.map(([, error]) => error),
    ...vector(profile.velocity_radii, MAX_VELOCITIES),
  ];

  if (!data.every(Number.isFinite)) throw new RangeError('Invalid profile numbers');
  return data;
}

/** Enable a model flag only for an explicit boolean true. */
function optionFlag(value: boolean | undefined, flag: number): number {
  if (value !== undefined && typeof value !== 'boolean') {
    throw new TypeError('Expected boolean model options');
  }
  return value ? flag : 0;
}

/** Apply the annular convention to both branches and the dynamical controls only to joint fits. */
function modelFlags(profile: Profile, options: FitOptions, sampling = false): { lens: number; joint: number } {
  const keys = sampling ? ['exactAnnuli', 'physicalOnly', 'fixedDepletion', 'massRadii', 'keepDraws'] : ['exactAnnuli'];
  if (
    !options ||
    typeof options !== 'object' ||
    Array.isArray(options) ||
    Object.getOwnPropertyNames(options).some((key) => !keys.includes(key))
  ) {
    throw new TypeError('Invalid model options');
  }

  const lens = (profile.fixed ? 0 : FREE_CALIBRATION) | optionFlag(options.exactAnnuli, EXACT_ANNULI);
  let joint = lens | VELOCITIES;
  if (sampling) {
    joint |= optionFlag(options.physicalOnly, PHYSICAL_ONLY);
    joint |= optionFlag(options.fixedDepletion, FIXED_DEPLETION);
  }
  return { lens, joint };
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

  const velocityRadii = input.slice(input.length - velocities);
  return { lib, width, bins, velocities, parameters, velocityRadii };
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
  const dynamicsEnd = flags & FIXED_DEPLETION ? calibration - 1 : calibration;
  const active = summary.slice(0, flags & VELOCITIES ? dynamicsEnd : input.bins);
  if (flags & FREE_CALIBRATION) active.push(...summary.slice(calibration, input.parameters));

  for (const estimate of active) {
    if (![estimate.center, estimate.sd, estimate.split].every(Number.isFinite)) {
      throw new Error('Invalid or constant sampled parameter');
    }
  }

  return active;
}

/** Validate and copy independent radii before sampling or invoking callbacks. */
function massGrid(radii: number[] | Float64Array): number[] {
  const grid = vector(radii, MAX_RADII);
  if (grid.some((r, i) => r <= (i ? grid[i - 1] : 1e-8) || r >= 20)) {
    throw new RangeError('Invalid spherical mass radii');
  }
  return grid;
}

/** Reuse one grid and native output view until the next evaluation. */
function sphericalEvaluator(input: Prepared, radii: number[]) {
  const { lib, parameters } = input;
  const grid = new Float64Array(lib.memory.buffer, lib.radius_buffer(), radii.length);
  const values = new Float64Array(lib.memory.buffer, lib.parameter_buffer(), parameters);
  const output = new Float64Array(lib.memory.buffer, lib.draw_buffer(), 2 * radii.length - 1);
  grid.set(radii);

  return (row: number[] | Float64Array): Float64Array => {
    if (row.length !== parameters) throw new RangeError('Invalid parameters');
    values.set(row);
    check(lib.evaluate_spherical(parameters, radii.length));
    return output;
  };
}

/** Use each retained exterior slope and preserve row order for adjacent shell diagnostics. */
function derivedBands(input: Prepared, draws: Float64Array, radii: number[]): MassBands {
  const evaluate = sphericalEvaluator(input, radii);
  const mass = new Float64Array(TOTAL_DRAWS * radii.length);

  for (let row = 0; row < TOTAL_DRAWS; row++) {
    const start = row * input.width;
    const output = evaluate(draws.subarray(start, start + input.parameters));
    mass.set(output.subarray(0, radii.length), row * radii.length);
  }

  return massBands(radii, mass, radii.length, 0);
}

/** Select masses and predicted channels for one likelihood. */
function run(
  input: Prepared, flags: number, tick: (done: number) => void, keepDraws: boolean, radii?: number[],
): Fit {
  const { width, bins, velocities, parameters } = input;
  const draws = sample(input, flags, tick);
  const summary = Array.from({ length: width }, (_, column) => summarize(draws, width, column));
  const active = activeParameters(summary, input, flags);
  const diagnostics = active.map(estimate => rankDiagnostics(draws, width, summary.indexOf(estimate)));

  const joint = (flags & VELOCITIES) !== 0;
  const sphericalStart = parameters + bins;
  const channelStart = sphericalStart + velocities;

  return {
    ...(keepDraws ? { draws, width } : {}),
    density: summary.slice(0, bins),
    covariance: sampleCovariance(draws, width, bins),
    mass: summary.slice(parameters, sphericalStart),
    sphere: joint ? summary.slice(sphericalStart, channelStart) : null,
    velocity_diagnostics: joint ? massBands(input.velocityRadii, draws, width, sphericalStart) : null,
    mass_bands: joint && radii ? derivedBands(input, draws, radii) : null,
    parameters: active.length,
    rhat: diagnostics.map(value => value.rhat),
    bulkEss: diagnostics.map(value => value.bulkEss),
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

/** Pack physical edges, reconstructed convergence and its fixed total covariance. */
async function prepareHalo(result: Fit | Convergence, edges: number[], options: NfwGeometry & CovarianceOptions) {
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

  return { lib, bins, rhoCritical, sigmaCritical, covariance };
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
  if (typeof velocities !== 'boolean') throw new TypeError('Specify velocities as a boolean');
  const { lens, joint } = modelFlags(profile, options);
  const { lib, width, parameters: count } = await prepare(profile);
  const values = vector(parameters, count);
  if (values.length !== count) {
    throw new RangeError('Invalid parameters');
  }

  new Float64Array(lib.memory.buffer, lib.parameter_buffer(), count).set(values);
  check(lib.projected(count, velocities ? joint : lens));

  return new Float64Array(lib.memory.buffer, lib.draw_buffer(), width).slice();
}

/** Evaluate signed masses for a full prediction vector, flagging values below -1e-9. */
export async function sphericalMass(
  profile: Profile,
  parameters: number[] | Float64Array,
  radii: number[] | Float64Array,
): Promise<SphericalMass> {
  const grid = massGrid(radii);
  const values = vector(parameters, MAX_PARAMETERS);
  const input = await prepare(profile);
  const output = sphericalEvaluator(input, grid)(values);
  const mass = Array.from(output.subarray(0, grid.length));
  const shell_mass = Array.from(output.subarray(grid.length));

  return {
    radii: grid, mass, shell_mass,
    negative_mass: mass.map((value) => value < -MASS_TOLERANCE),
    drop: shell_mass.map((value) => value < -MASS_TOLERANCE),
  };
}

/** Fit both likelihoods with the same annular convention. Report each completed chain. */
export async function fit(
  profile: Profile,
  tick: (done: number) => void = () => {},
  options: FitOptions = {},
): Promise<{ lens: Fit; joint: Fit }> {
  const { lens, joint } = modelFlags(profile, options, true);
  const keepDraws = optionFlag(options.keepDraws, 1) === 1;
  const radii = options.massRadii === undefined ? undefined : massGrid(options.massRadii);
  const input = await prepare(profile);

  return { lens: run(input, lens, tick, keepDraws), joint: run(input, joint, tick, keepDraws, radii) };
}

/** Return relative absolute profile error and fractional uncertainty against independent truth (Eq. 40). */
export function score(result: Fit, truth: number[] | Float64Array): Pair {
  const reference = vector(truth, MAX_BINS);
  if (!Array.isArray(result.density) || result.density.length !== reference.length) {
    throw new RangeError('Expected matching convergence vectors');
  }

  let total = 0;
  let error = 0;
  let width = 0;
  for (const [index, value] of reference.entries()) {
    const { center, sd } = result.density[index];
    if (value < 0 || !Number.isFinite(center) || !Number.isFinite(sd) || sd < 0) {
      throw new RangeError('Invalid convergence or uncertainty');
    }
    total += value;
    error += Math.abs(center - value);
    width += sd;
  }

  if (total <= 0 || ![total, error / total, width / total].every(Number.isFinite)) {
    throw new RangeError('Invalid truth total or profile score');
  }
  return [error / total, width / total];
}

/** Auto and signed cross spectra for a second population in the leading bins. */
export interface InnerSpectrum {
  innerBins: number;
  innerPower: number[];
  crossPower: number[];
}

/** Read a square convergence covariance from the current instance. */
function scatterMatrix(lib: Core, bins: number): number[][] {
  const output = new Float64Array(lib.memory.buffer, lib.draw_buffer(), bins * bins);
  return Array.from({ length: bins }, (_, i) => Array.from(output.subarray(i * bins, (i + 1) * bins)));
}

/** Integrate far-background convergence spectra for outer angular edges in radians. */
export async function lssCovariance(
  theta: number[],
  ell: number[],
  power: number[],
  inner?: InnerSpectrum,
): Promise<number[][]> {
  const angles = vector(theta, MAX_BINS);
  const nodes = vector(ell, 8192);
  const fields = [vector(power, nodes.length)];
  let split = 0;

  if (inner !== undefined) {
    split = inner.innerBins;
    if (!Number.isInteger(split) || split <= 0 || split >= angles.length) {
      throw new RangeError('Expected two nonempty source populations');
    }
    fields.push(vector(inner.innerPower, nodes.length), vector(inner.crossPower, nodes.length));
  }
  if (fields.some((field) => field.length !== nodes.length)) {
    throw new RangeError('Expected one power per multipole');
  }

  const input = [angles, nodes, ...fields].flat();
  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.scatter_buffer(), input.length).set(input);
  check(lib.lss_covariance(angles.length, nodes.length, split));
  return scatterMatrix(lib, angles.length);
}

/** Compute diagonal intrinsic covariance from representative convergence and fractional scatter. */
export async function intrinsicCovariance(
  kappa: number[] | Float64Array,
  fraction: number,
): Promise<number[][]> {
  const profile = vector(kappa, MAX_BINS);
  if (!Number.isFinite(fraction)) throw new RangeError('Expected finite fractional scatter');

  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.scatter_buffer(), profile.length).set(profile);
  check(lib.intrinsic_covariance(profile.length, fraction));
  return scatterMatrix(lib, profile.length);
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
  const { lib, bins, rhoCritical, sigmaCritical, covariance } = await prepareHalo(result, edges, options);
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

/** Integrate the fixed-covariance likelihood over log mass and log concentration in fitNfw units. */
export async function nfwPosterior(
  result: Fit | Convergence,
  edges: number[],
  options: NfwGeometry & CovarianceOptions & { gridSize?: number },
): Promise<NfwPosterior> {
  const { gridSize = 256 } = options;
  if (!Number.isInteger(gridSize) || gridSize < 32 || gridSize > 512) {
    throw new RangeError('Expected an integer grid size from 32 through 512');
  }

  const { lib, bins, rhoCritical, sigmaCritical, covariance } = await prepareHalo(result, edges, options);
  const status = lib.nfw_posterior(bins, rhoCritical, sigmaCritical, gridSize);
  if (status === 4) throw new RangeError('Nonfinite NFW likelihood or unresolved posterior grid');
  check(status);

  const offset = 22 + 6 * bins;
  const output = new Float64Array(lib.memory.buffer, lib.draw_buffer(), offset + gridSize ** 2);
  const [log_normalization, effective_cells, peak_fraction] = output;

  /** Read one interval from the packed parameter and mass summaries. */
  function interval(index: number): NfwInterval {
    const start = 7 + index * 3;
    return [output[start], output[start + 1], output[start + 2]];
  }

  return {
    mass_200c: interval(0), concentration_200c: interval(1), radius_200c: interval(2),
    mass_500c: interval(3), radius_500c: interval(4),
    enclosed_mass: Array.from({ length: bins }, (_, i) => interval(5 + i)),
    projected_mass: Array.from({ length: bins }, (_, i) => interval(5 + bins + i)),
    grid_size: gridSize, log_normalization, effective_cells, peak_fraction,
    edge_probability: Array.from(output.subarray(3, 7)), weights: output.slice(offset), covariance,
  };
}
