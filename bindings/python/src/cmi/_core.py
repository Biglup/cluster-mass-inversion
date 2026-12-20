"""Buffer management and sampler diagnostics for the simple C ABI."""
import numpy as np
from scipy.stats import norm, rankdata
from ._native import ffi, lib

SEEDS = (19321, 53239, 81929, 114283)


def _ptr(a):
    return ffi.from_buffer('double[]', a)


def _check(rc):
    if rc == lib.CMI_OK:
        return
    message = {
        1: 'Invalid profile or parameter vector',
        2: 'Invalid sampler initialization',
        3: 'Buffer capacity exceeded',
        4: 'Nonfinite response'
    }
    raise ValueError(message.get(rc, 'C core error'))


def pack(e, ns, v, cal, obs, sd, fg, sigma):
    e = np.asarray(e, dtype=float)
    v = np.asarray(v, dtype=float)
    if e.ndim != 1 or v.ndim != 1:
        raise ValueError('Expected one-dimensional grids')
    x = np.zeros(lib.CMI_MAX_INPUT)
    data = np.concatenate(([len(e), ns, len(v), sigma, fg], e, cal.ravel(), obs, sd, v))
    if len(data) > len(x):
        raise ValueError('Grid exceeds solver capacity')
    x[:len(data)] = data
    length = ffi.new('int *')
    _check(lib.cmi_prepare(_ptr(x), len(data), len(x), length))
    return x[:length[0]]


def _width(x):
    k, ns, nv = map(int, x[:3])
    return k + 7 + k + nv + ns + 2 * (k - ns - 1) + nv


def predict(x, z, flags):
    z = np.ascontiguousarray(z, dtype=float)
    row = np.empty(_width(x))
    _check(lib.cmi_predict(_ptr(x), len(x), _ptr(z), z.size, flags, _ptr(row), row.size))
    return row


def run(x, flags, thin):
    y = np.empty((4, lib.CMI_KEEP, _width(x)))
    for i, seed in enumerate(SEEDS):
        _check(lib.cmi_sample(_ptr(x), len(x), flags, seed, i, thin, _ptr(y[i]), y[i].size))
    if not np.isfinite(y).all():
        raise ArithmeticError('Nonfinite result')
    return y


def diagnostics(values):
    # Rank-normalized split R-hat including folded ranks. Bulk ESS uses
    # the initial positive, monotone paired autocorrelation sequence.
    split = values.reshape(8, 500, -1)
    n = split.shape[1]

    def ranks(a):
        return norm.ppf(
            (rankdata(a.reshape(-1, a.shape[-1]), axis=0) - .375) / (8 * n + .25)).reshape(a.shape)

    def basic(z):
        w = z.var(1, ddof=1).mean(0)
        total = w * (n - 1) / n + z.mean(1).var(0, ddof=1)
        return np.sqrt(total / w), w, total

    z = ranks(split)
    r, w, total = basic(z)
    folded = basic(ranks(abs(split - np.median(split, axis=(0, 1)))))[0]
    spectrum = np.fft.rfft(z - z.mean(1, keepdims=True), n=2 * n, axis=1)
    acov = np.fft.irfft(abs(spectrum)**2, axis=1)[:, :n].mean(0) / n
    rho = 1 - (w - acov) / total
    rho[0] = 1
    pairs = np.maximum(0, np.minimum.accumulate(rho[::2] + rho[1::2], axis=0))
    ess = 8 * n / np.maximum(1, 2 * pairs.sum(0) - 1)
    return np.maximum(r, folded), ess


def summary(y, k=15):
    a = y.reshape(-1, y.shape[-1])
    mid = np.median(a, axis=0)
    r = abs(a - mid)
    mad = np.median(r, axis=0)
    u = r / (6 * np.where(mad > 0, mad, 1))
    weights = np.maximum(0, 1 - u * u)**2
    biweight = mid + np.sum(weights * (a - mid), axis=0) / np.sum(weights, axis=0)
    varying = np.ptp(a, axis=0) > 0
    rh = np.ones(len(mid))
    ess = np.zeros(len(mid))
    rh[varying], ess[varying] = diagnostics(y[:, :, varying])
    return dict(quantiles=np.quantile(a, [.16, .5, .84], axis=0).T.tolist(),
                biweight=biweight.tolist(), rhat=rh.tolist(), bulk_ess=ess.tolist(),
                covariance=np.cov(a[:, :k + 7], rowvar=False).tolist())
