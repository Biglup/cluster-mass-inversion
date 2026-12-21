# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare paired reconstructions across spherical NFW inputs and independent noise."""

# INCLUDES ********************************************************************

from concurrent.futures import ProcessPoolExecutor
from importlib.metadata import version
from itertools import product
import json
from pathlib import Path
import platform

import numpy as np

from cmi import CHANNELS, fit, load, predict, score, velocity_error
from cmi.cosmology import distances
from cmi.halo import nfw_kappa

# CONSTANTS *******************************************************************

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'docs/validation.json'
MASSES = (3.57, 7., 14.)
CONCENTRATIONS = (2.5, 3.48, 5.5)
REPEATS = 8
SEED = 20262100
METHODS = dict(lensing=dict(velocities=False), physical=dict(physical_only=True), joint={})

# INTERNAL FUNCTIONS **********************************************************


def _statistics(result, truth):
    """Score the biweight centers and tally marginal interval hits and shell decreases."""
    error, width = score(result, truth)
    lower, _, upper = result['quantiles'][:len(truth)].T
    covered = (lower <= truth) & (truth <= upper)
    row = dict(error=error, width=width, covered=covered.astype(int).tolist(),
               sigma=result['sigma'].tolist(), max_rhat=max(result['rhat']),
               min_bulk_ess=min(result['bulk_ess']))
    if result['velocity_diagnostics'] is not None:
        row['drop_fraction'] = result['velocity_diagnostics']['any_drop_fraction']
    return row


# PUBLIC FUNCTIONS ************************************************************


def mock(mass, concentration, seed):
    """Generate a noisy weak profile from binned NFW convergence and CMI dynamics."""
    profile = load(ROOT / 'testdata/weak.json')
    profile['source'] = f'NFW M200c={mass}, c200c={concentration}, noise seed {seed}'
    edges = profile['edges']
    convergence = nfw_kappa(edges + [edges[-1] * 1.001], mass, concentration,
                            rho_critical=distances(.21)['rho_critical'],
                            sigma_critical=profile['sigma'])
    parameters = [*convergence, 1.4, 7., *np.mean(profile['calibration'], axis=1)]
    count = sum(len(profile[key]) for key in CHANNELS)
    means = iter(predict(profile, parameters)[-count:])
    rng = np.random.Generator(np.random.PCG64(seed))
    for channel in CHANNELS:
        for pair in profile[channel]:
            mean = next(means)
            if channel == 'amplitude':
                pair[1] = velocity_error(mean, 40., includes_projection=False)
            pair[0] = rng.normal(mean, pair[1])
    return profile, convergence[:-1]


def trial(case):
    """Use identical observations and default chain streams for all three fits."""
    mass, concentration, seed = case
    profile, truth = mock(mass, concentration, seed)
    row = dict(mass=mass, concentration=concentration, seed=seed)
    for method, options in METHODS.items():
        result = fit(profile, **options)
        row[method] = _statistics(result, truth)
    return row


def cases():
    """Assign one deterministic observation seed to each grid point and repeat."""
    grid = product(MASSES, CONCENTRATIONS, range(REPEATS))
    return [(mass, concentration, SEED + i) for i, (mass, concentration, _) in enumerate(grid)]


def summary(trials):
    """Average the balanced grid, retaining paired differences within each halo."""
    if [(t['mass'], t['concentration'], t['seed']) for t in trials] != cases():
        raise ValueError('Expected complete grid in seed order')
    methods = {}
    for name in METHODS:
        rows = [t[name] for t in trials]
        hits = np.array([r['covered'] for r in rows])
        methods[name] = dict(mean_error=np.mean([r['error'] for r in rows]),
                             mean_width=np.mean([r['width'] for r in rows]),
                             coverage=hits.mean(), coverage_by_bin=hits.mean(axis=0).tolist(),
                             max_rhat=max(r['max_rhat'] for r in rows),
                             min_bulk_ess=min(r['min_bulk_ess'] for r in rows))
        if name != 'lensing':
            methods[name]['mean_drop_fraction'] = np.mean([r['drop_fraction'] for r in rows])

    comparisons = {}
    for fit_name, control in [('joint', 'lensing'), ('joint', 'physical'), ('physical', 'lensing')]:
        changes = {}
        for key in ('error', 'width'):
            paired = np.array([t[fit_name][key] - t[control][key] for t in trials])
            cells = paired.reshape(-1, REPEATS)
            changes[key] = dict(mean_change=paired.mean(), decreased=int((paired < 0).sum()),
                                standard_error=np.sqrt(cells.var(axis=1, ddof=1).mean() / len(trials)),
                                by_halo=cells.mean(axis=1).reshape(len(MASSES), -1).tolist())
        gains = [np.array(t[control]['sigma']) / t[fit_name]['sigma'] - 1 for t in trials]
        changes['mean_precision_gain'] = np.mean(gains, axis=0).tolist()
        comparisons[fit_name + '_minus_' + control] = changes
    return dict(methods=methods, comparisons=comparisons)


def archive(versions, trials):
    """Store the aggregate results and all paired measurements as strict JSON."""
    record = dict(versions=versions, summary=summary(trials), trials=trials)
    OUTPUT.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')


def main():
    """Archive the paired trials in seed order, independently of worker scheduling."""
    versions = {name: version(name) for name in ('cluster-mass-inversion', 'numpy', 'scipy')}
    versions.update(python=platform.python_version(), system=platform.system(), machine=platform.machine())
    trials = []
    with ProcessPoolExecutor(max_workers=2) as workers:
        for result in workers.map(trial, cases()):
            trials.append(result)
            print('Completed', result['seed'], flush=True)
    archive(versions, trials)


if __name__ == '__main__':
    main()
