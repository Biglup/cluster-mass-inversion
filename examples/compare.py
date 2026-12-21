# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Compare lensing-only and joint fits to a radial profile with optional matched truth."""

# INCLUDES ********************************************************************

import argparse
import json
from math import isfinite
from pathlib import Path

from cmi import CHANNELS, fit, load, prepare, score

# CONSTANTS *******************************************************************

_DATA = Path(__file__).resolve().parents[1] / 'testdata'
_FIELDS = set(CHANNELS) | {'source', 'kind', 'edges', 'sigma', 'fg', 'calibration', 'velocity_radii'}

# INTERNAL FUNCTIONS **********************************************************


def _matched_truth(profile, truth):
    """Require matching provenance, physical bin edges and far-source normalization."""
    if not isinstance(truth, dict) or set(truth) != {'source', 'kind', 'edges', 'sigma', 'kappa'}:
        raise ValueError('Truth requires source, kind, edges, sigma and kappa')
    if type(truth['sigma']) not in (int, float):
        raise ValueError('Expected numeric truth sigma')
    edges = truth['edges']
    if not isinstance(edges, list) or any(type(x) not in (int, float) for x in edges):
        raise ValueError('Expected numeric truth edges')
    for key in ('source', 'kind', 'edges', 'sigma'):
        if truth[key] != profile[key]:
            raise ValueError('Mismatched truth ' + key)

    values = truth['kappa']
    if (not isinstance(values, list) or len(values) != len(profile['edges'])
            or any(type(x) not in (int, float) or not isfinite(x) or x < 0 for x in values)
            or not 0 < sum(values) < float('inf')):
        raise ValueError('Expected one finite nonnegative convergence per bin with positive total')
    return values


# PUBLIC FUNCTIONS ************************************************************


def inputs(path=None, truth_path=None):
    """Validate radial inputs before sampling, using bundled truth only for the default profile."""
    profile = load(path if path is not None else _DATA / 'weak.json')
    if not isinstance(profile, dict):
        raise ValueError('Expected a radial profile')
    missing = _FIELDS.difference(profile)
    if missing:
        raise ValueError('Missing radial inputs: ' + ', '.join(sorted(missing)))
    prepare(profile)

    if truth_path is None:
        if path is not None:
            return profile, None
        truth_path = _DATA / 'weak-truth.json'

    truth = json.loads(Path(truth_path).read_text())
    return profile, _matched_truth(profile, truth)


def main():
    """Check data sufficiency and optionally fit both models and report Eq. 40."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile', nargs='?', help='JSON or LENSPROF profile, default synthetic weak')
    parser.add_argument('--truth', help='Matched convergence JSON with profile metadata')
    parser.add_argument('--check', action='store_true', help='Validate without sampling')
    args = parser.parse_args()
    try:
        profile, truth = inputs(args.profile, args.truth)
    except (OSError, ValueError, TypeError, AttributeError, OverflowError) as error:
        parser.error(str(error))

    print(profile['kind'], profile['source'])
    print('Validated radial measurements', {key: len(profile[key]) for key in CHANNELS})
    print('Eq. 40 unavailable without truth' if truth is None else 'Eq. 40 inputs validated')
    if args.check:
        return

    lens = fit(profile, velocities=False)
    joint = fit(profile)
    for name, result in [('Lensing', lens), ('Joint', joint)]:
        print(name, 'max R-hat', max(result['rhat']), 'min bulk ESS', min(result['bulk_ess']))
        if truth is not None:
            error, uncertainty = score(result, truth)
            print(name, 'Eq. 40 delta', error, 'Delta', uncertainty)
    print('Precision ratios', lens['sigma'] / joint['sigma'])


if __name__ == '__main__':
    main()
