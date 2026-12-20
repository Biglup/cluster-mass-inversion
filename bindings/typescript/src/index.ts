import { wasm } from './wasm.js';

export type Pair = [number, number];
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
export interface Estimate {
  center: number;
  sd: number;
  lo: number;
  hi: number;
  split: number | null;
}
export interface Fit {
  density: Estimate[];
  mass: Estimate[];
  sphere: Estimate[] | null;
  parameters: number;
  maxSplit: number;
  F: Estimate | null;
  predicted: Estimate[];
}

function check(rc: number): void {
  if (rc !== 0) throw new RangeError('C core rejected call, status ' + rc);
}

function encode(d: Profile): number[] {
  const fields = [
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
  if (
    fields.some((key) => !Object.prototype.hasOwnProperty.call(d, key)) ||
    Object.keys(d).some((key) => !fields.includes(key) && key !== 'fixed') ||
    !['synthetic', 'observed'].includes(d.kind) ||
    !d.source.trim() ||
    (d.fixed !== undefined && typeof d.fixed !== 'boolean')
  ) {
    throw new TypeError('Unexpected profile fields or missing provenance');
  }
  const k = d.edges.length,
    ns = d.aperture.length,
    nv = d.velocity_radii.length;
  if (
    k > 64 ||
    nv > 32 ||
    d.calibration.length !== 4 ||
    d.amplitude.length !== nv ||
    d.shear.length !== k - ns - 1 ||
    d.counts.length !== d.shear.length
  ) {
    throw new RangeError('Mismatched profile dimensions');
  }
  const rows = [...d.aperture, ...d.shear, ...d.counts, ...d.amplitude];
  if ([...d.calibration, ...rows].some((pair) => !Array.isArray(pair) || pair.length !== 2)) {
    throw new TypeError('Expected pairs');
  }
  const data = [
    k,
    ns,
    nv,
    d.sigma,
    d.fg,
    ...d.edges,
    ...d.calibration.flat(),
    ...rows.map((a) => a[0]),
    ...rows.map((a) => a[1]),
    ...d.velocity_radii,
  ];
  if (!data.every(Number.isFinite)) throw new RangeError('Invalid profile numbers');
  return data;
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

/** Expand one calibrated profile in its own instance. */
async function prepare(profile: Profile) {
  const input = encode(profile);
  const lib = await instantiate();
  new Float64Array(lib.memory.buffer, lib.input_buffer(), input.length).set(input);
  check(lib.prepare(input.length));
  const [k, ns, nv] = input;
  const p = k + 7,
    width = p + k + nv + ns + 2 * (k - ns - 1) + nv;
  return { lib, width, k, nv, p };
}

export async function predict(
  profile: Profile,
  parameters: number[],
  velocities = true,
): Promise<Float64Array> {
  const flags = (velocities ? 1 : 0) + (profile.fixed ? 0 : 2);
  const { lib, width, p } = await prepare(profile);
  if (parameters.length !== p || !parameters.every(Number.isFinite))
    throw new RangeError('Invalid parameters');
  new Float64Array(lib.memory.buffer, lib.parameter_buffer(), p).set(parameters);
  check(lib.projected(p, flags));
  return new Float64Array(lib.memory.buffer, lib.draw_buffer(), width).slice();
}

function summarize(data: Float64Array, n: number, width: number, j: number): Estimate {
  const series = Float64Array.from({ length: n }, (_, i) => data[width * i + j]),
    sorted = series.slice().sort();
  function q(a: Float64Array, t: number) {
    const h = t * (n - 1),
      i = Math.floor(h);
    return a[i] + (h - i) * (a[i + 1] - a[i]);
  }
  const med = q(sorted, 0.5),
    mad = q(sorted.map((x) => Math.abs(x - med)).sort(), 0.5);
  let W = 0,
    A = 0,
    avg = 0,
    ss = 0;
  const means = new Float64Array(8);
  for (let i = 0; i < n; i++) {
    const x = series[i],
      u = (x - med) / (6 * (mad || 1)),
      w = Math.max(0, 1 - u * u) ** 2;
    W += w;
    A += w * (x - med);
    avg += x / n;
    means[Math.floor(i / 500)] += x / 500;
  }
  let within = 0,
    between = 0;
  for (let i = 0; i < n; i++) {
    ss += (series[i] - avg) ** 2;
    within += (series[i] - means[Math.floor(i / 500)]) ** 2;
  }
  for (const m of means) between += (m - avg) ** 2;
  const split = within > 0 ? Math.sqrt(499 / 500 + between / 7 / (within / (8 * 499))) : null;
  return {
    center: med + A / W,
    sd: Math.sqrt(ss / (n - 1)),
    lo: q(sorted, 0.16),
    hi: q(sorted, 0.84),
    split,
  };
}

/** Run in a worker on interactive pages. Callbacks fire between sequential chains. */
export async function fit(
  profile: Profile,
  tick: (done: number) => void = () => {},
): Promise<{ lens: Fit; joint: Fit }> {
  const free = !profile.fixed;
  const { lib, width, k, nv, p } = await prepare(profile);
  const seeds = [19321, 53239, 81929, 114283];
  function run(joint: number): Fit {
    const flags = joint + (free ? 2 : 0);
    const all = new Float64Array(4000 * width);
    for (let c = 0; c < 4; c++) {
      check(lib.solve(flags, seeds[c], c, 24));
      all.set(
        new Float64Array(lib.memory.buffer, lib.draw_buffer(), width * 1000),
        c * 1000 * width,
      );
      tick(joint * 4 + c + 1);
    }
    const summary = Array.from({ length: width }, (_, j) => summarize(all, 4000, width, j));
    const active = summary
      .slice(0, k + (joint ? 3 : 0))
      .concat(free ? summary.slice(k + 3, k + 7) : []);
    if (
      active.some(
        (s) => !Number.isFinite(s.center) || !Number.isFinite(s.sd) || !Number.isFinite(s.split),
      )
    ) {
      throw new Error('Invalid or constant sampled parameter');
    }
    return {
      density: summary.slice(0, k),
      mass: summary.slice(p, p + k),
      sphere: joint ? summary.slice(p + k, p + k + nv) : null,
      parameters: active.length,
      maxSplit: Math.max(...active.map((s) => s.split as number)),
      F: joint ? summary[k + 2] : null,
      predicted: summary.slice(p + k + nv, joint ? width : width - nv),
    };
  }
  return { lens: run(0), joint: run(1) };
}
