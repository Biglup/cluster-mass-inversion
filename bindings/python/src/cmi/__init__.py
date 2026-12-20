"""Local research interface for the Biglup radial inversion prototype."""
import json
from pathlib import Path
import numpy as np
from . import _core as core

CHANNELS = ('aperture', 'shear', 'counts', 'amplitude')


def _fits(path):
    from astropy.io import fits
    with fits.open(path, memmap=False) as f:
        tables = [hdu for hdu in f if hdu.header.get('LENSPROF') == 1]
        if len(tables) != 1:
            raise ValueError('Expected exactly one LENSPROF 1 table')
        h, data = tables[0].header, tables[0].data
        units = {
            'RADUNIT': 'Mpc/h',
            'MASSUNIT': '1e14Msun/h',
            'VELUNIT': 'km/s',
            'CNTUNIT': 'arcmin-2',
            'SIGUNIT': '1e14hMsun/Mpc2'
        }
        if any(h.get(k) != v for k, v in units.items()):
            raise ValueError('Check FITS units')
        d = dict(kind=h['KIND'], source=h['SOURCE'], sigma=h['SIGCRIT'], fg=h['FG'],
                 fixed=h['FIXCAL'], edges=[], velocity_radii=[],
                 calibration=[[h[k + 'LO'], h[k + 'HI']] for k in ['WG', 'WM', 'N0', 'ALPHA']])
        d.update({k: [] for k in CHANNELS})
        last = -1
        for row in data:
            ch = row['CHANNEL'].strip().lower()
            group = CHANNELS.index(ch)
            a, b = float(row['R_LO']), float(row['R_HI'])
            if group < last:
                raise ValueError('Wrong channel order')
            last = group
            if ch == 'aperture':
                if a != 0: raise ValueError('Invalid inner aperture edge')
                d['edges'].append(b)
            elif ch == 'shear':
                if not d[ch]: d['edges'].append(a)
                if a != d['edges'][-1]: raise ValueError('Noncontiguous edges')
                d['edges'].append(b)
            elif ch == 'counts':
                i = len(d['aperture']) + len(d[ch])
                if d['edges'][i:i + 2] != [a, b]: raise ValueError('Mismatched annuli')
            else:
                if a != b: raise ValueError('Invalid velocity sample')
                d['velocity_radii'].append(b)
            d[ch].append([float(row['VALUE']), float(row['ERROR'])])
        return d


def load(path):
    """Load JSON or one LENSPROF 1 binary table, without guessing unit conversions."""
    path = Path(path)
    return json.loads(path.read_text()) if path.suffix.lower() == '.json' else _fits(path)


def prepare(d):
    """Return the packed float64 buffer for the C11 API."""
    fields = set(CHANNELS) | {
        'kind', 'source', 'sigma', 'fg', 'edges', 'velocity_radii', 'calibration'
    }
    if set(d) - {'fixed'} != fields or not isinstance(d.get('fixed', False), bool):
        raise ValueError('Unexpected profile keys or calibration mode')
    if d['kind'] not in ('synthetic', 'observed') or not d['source'].strip():
        raise ValueError('Declare the data source')
    e, v = d['edges'], d['velocity_radii']
    ns = len(d['aperture'])
    nw = len(e) - ns - 1
    rows = []
    for name, n in zip(CHANNELS, (ns, nw, nw, len(v))):
        if n == 0 and name == 'aperture': continue
        a = np.asarray(d[name], dtype=float)
        if a.shape != (n, 2): raise ValueError('Check ' + name + ' shape')
        rows.extend(a)
    cal = np.asarray(d['calibration'], dtype=float)
    if (cal.shape != (4, 2) or np.any(cal[:, 0] >= cal[:, 1]) or np.any(cal[:3, 0] <= 0)
            or np.any(cal[:2, 1] > 1)):
        raise ValueError('Check calibration bounds')
    obs, sd = np.asarray(rows).T
    return core.pack(e, ns, v, cal, obs, sd, d['fg'], d['sigma'])


def fit(profile, *, velocities=True, keep_draws=False):
    """Fit one profile. See README for units, defaults, checks and limitations."""
    if not isinstance(profile, dict):
        profile = load(profile)
    x = prepare(profile)
    k, ns, nv = map(int, x[:3])
    fixed = profile.get('fixed', False)
    flags = int(bool(velocities)) + (0 if fixed else 2)
    chains = core.run(x, flags, 24)
    # Select active variables only. Fixed calibration and inactive velocities
    # do not get entries in the sampled-parameter covariance matrix.
    ids = list(range(k))
    labels = ['kappa_' + str(i) for i in ids]
    if velocities:
        ids.extend([k, k + 1, k + 2])
        labels.extend(['kappa_ext', 'q', 'depletion'])
    if not fixed:
        ids.extend(range(k + 3, k + 7))
        labels.extend(['Wg', 'Wmu', 'n0', 'alpha'])
    draws = chains[:, :, ids]
    if np.any(np.ptp(draws, axis=(0, 1)) == 0):
        raise ArithmeticError('At least one active parameter did not vary')
    stats = core.summary(chains, k)
    cov = np.array(stats['covariance'])[np.ix_(ids, ids)]
    quant = np.array(stats['quantiles'])
    center = np.array(stats['biweight'])
    p = k + 7
    result = dict(names=labels, center=center[ids], covariance=cov, quantiles=quant[ids],
                  kappa=center[:k], sigma=np.sqrt(cov.diagonal()[:k]),
                  projected_mass=center[p:p + k],
                  spherical_mass=center[p + k:p + k + nv] if velocities else None,
                  rhat=np.array(stats['rhat'])[ids], bulk_ess=np.array(stats['bulk_ess'])[ids],
                  seeds=list(core.SEEDS), flags=flags)
    if keep_draws: result['draws'] = draws
    return result


def score(fit_result, truth):
    """Equation 40. Requires an independent convergence vector in identical bins."""
    t = np.asarray(truth, dtype=float)
    x = fit_result['kappa']
    if t.shape != x.shape or not np.isfinite(t).all() or np.any(t < 0) or not t.sum() > 0:
        raise ValueError('Invalid truth profile')
    return float(np.abs(x - t).sum() / t.sum()), float(fit_result['sigma'].sum() / t.sum())


def predict(profile, parameters, *, velocities=True):
    """Return one forward-model row in the order specified in docs/architecture.md."""
    if not isinstance(profile, dict):
        profile = load(profile)
    flags = int(bool(velocities)) + (0 if profile.get('fixed', False) else 2)
    return core.predict(prepare(profile), parameters, flags)
