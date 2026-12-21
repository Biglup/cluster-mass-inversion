# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Regenerate the four-panel comparison of the weak synthetic profile."""

# INCLUDES ********************************************************************

from math import log10
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np

from cmi import fit, load

# CONSTANTS *******************************************************************

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'testdata'
OUTPUT = ROOT / 'docs/figures/profile.svg'
INK = '#142D43'
LENS = '#B24B11'
JOINT = '#00716D'
WARNING = '#AC2751'
RULE = '#D4DFE6'
WIDTH = 448
HEIGHT = 214

# INTERNAL FUNCTIONS **********************************************************


def _scale(low, high, start, end, logarithmic=False):
    """Map physical data to the plotting range, rejecting clipped points."""
    def position(value):
        """Apply the chosen axis transform before linear interpolation."""
        if not low <= value <= high:
            raise ValueError(f'Value {value} outside figure limits [{low}, {high}]')
        if logarithmic:
            fraction = log10(value / low) / log10(high / low)
        else:
            fraction = (value - low) / (high - low)
        return round(start + (end - start) * fraction, 2)

    return position


def _text(x, y, label, size=16, color=INK, anchor='start', weight=400):
    """Place a label at its baseline."""
    return (f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{escape(str(label))}</text>')


def _line(x, y, end_x, end_y, color=RULE, width=1):
    """Draw a grid line or interval in panel coordinates."""
    return (f'<line x1="{x}" y1="{y}" x2="{end_x}" y2="{end_y}" '
            f'stroke="{color}" stroke-width="{width}"/>')


def _marker(x, y, color):
    """Distinguish the two fits by both shape and color."""
    if color == LENS:
        return f'<rect x="{x-4:.2f}" y="{y-4:.2f}" width="8" height="8" fill="{color}"/>'
    return f'<circle cx="{x}" cy="{y}" r="4.5" fill="{color}"/>'


def _curve(points, color):
    """Connect consecutive radii in their measured order."""
    coords = ' '.join(f'{x},{y}' for x, y in points)
    return f'<polyline fill="none" stroke="{color}" stroke-width="2.5" points="{coords}"/>'


def _axes(svg, title, subtitle, radii, ticks, y, *, mass=False):
    """Label the nonuniform radial bins or the independent linear velocity grid."""
    svg.append(_text(-54, -48, title, 22, weight=700))
    svg.append(_text(-54, -22, subtitle, color=WARNING if mass else INK))
    x = _scale(radii[0], radii[-1], 17, WIDTH - 17, not mass)
    for tick in ticks:
        svg.append(_line(0, y(tick), WIDTH, y(tick), INK if tick == 0 else RULE))
        svg.append(_text(-10, y(tick) + 5, tick, anchor='end'))
    for index, radius in enumerate(radii):
        svg.append(_line(x(radius), HEIGHT, x(radius), HEIGHT + 5, INK))
        if index % (3 if mass else 2) == 0:
            label = f'{radius:.3f}' if mass else f'{radius:.2f}'
            svg.append(_text(x(radius), HEIGHT + 24, label, anchor='middle'))
    axis = 'Velocity radius (Mpc/h)' if mass else 'Bin outer radius (Mpc/h, log scale)'
    svg.append(_text(WIDTH / 2, HEIGHT + 49, axis, anchor='middle', weight=700))
    return x


def _profiles(svg, edges, truth, lens, joint):
    """Plot convergence intervals and residuals normalized by each fit's own spread."""
    svg.append('<g id="convergence" transform="translate(82 144)">')
    y = _scale(.0002, .25, HEIGHT, 0, True)
    x = _axes(svg, 'A   Convergence κ', 'Dimensionless, log scale. Whiskers span 16% to 84%.',
              edges, [.2, .05, .01, .002, .0005], y)
    svg.append(_curve([(x(r), y(k)) for r, k in zip(edges, truth)], INK))
    for offset, color, result in [(-6, LENS, lens), (6, JOINT, joint)]:
        for r, k, (lo, _, hi) in zip(edges, result['kappa'], result['quantiles']):
            center = x(r) + offset
            svg.append(_line(center, y(lo), center, y(hi), color, 2))
            for value in (lo, hi):
                svg.append(_line(center - 4, y(value), center + 4, y(value), color, 2))
            svg.append(_marker(center, y(k), color))
    svg.append('</g>')

    svg.append('<g id="residuals" transform="translate(630 144)">')
    y = _scale(-4, 4, HEIGHT, 0)
    x = _axes(svg, 'B   Standardized residuals', '(Fitted κ − input κ) / posterior SD of κ',
              edges, [-4, -2, 0, 2, 4], y)
    for offset, color, result in [(-6, LENS, lens), (6, JOINT, joint)]:
        residual = (result['kappa'] - truth) / result['sigma']
        for radius, value in zip(edges, residual):
            center = x(radius) + offset
            svg.append(_line(center, y(0), center, y(value), color, 2))
            svg.append(_marker(center, y(value), color))
    svg.append('</g>')


def _precision(svg, edges, lens, joint):
    """Show the signed percentage change in inverse marginal standard deviation."""
    svg.append('<g id="precision" transform="translate(82 510)">')
    y = _scale(-5, 20, HEIGHT, 0)
    x = _axes(svg, 'C   Precision gain (%)', '100 × (σ lensing / σ joint − 1)',
              edges, [-5, 0, 5, 10, 15, 20], y)
    gain = 100 * (lens['sigma'] / joint['sigma'] - 1)
    for radius, value in zip(edges, gain):
        center = x(radius)
        color = JOINT if value >= 0 else LENS
        top = min(y(value), y(0))
        height = abs(y(value) - y(0))
        svg.append(f'<rect x="{center-12:.2f}" y="{top}" width="24" height="{height:.2f}" fill="{color}"/>')
        baseline = y(value) - 8 if value >= 0 else y(value) + 18
        svg.append(_text(center, round(baseline, 2), f'{value:+.1f}', 15, color, 'middle', 700))
    svg.append('</g>')


def _mass(svg, joint):
    """Keep all signed mass draws and flag the fraction with a negative shell."""
    svg.append('<g id="mass" transform="translate(630 510)">')
    bands = joint['velocity_diagnostics']
    radii = bands['radii']
    warning = f"Mass decreases in {bands['any_drop_fraction']:.1%} of joint draws on this grid."
    y = _scale(0, 16, HEIGHT, 0)
    x = _axes(svg, 'D   Spherical mass (10^14 Msun/h)', warning,
              radii, [0, 4, 8, 12, 16], y, mass=True)
    lower, _, upper = bands['quantiles'].T
    ribbon = [(x(r), y(k)) for r, k in zip(radii, upper)]
    ribbon.extend((x(r), y(k)) for r, k in zip(radii[::-1], lower[::-1]))
    coords = ' '.join(f'{a},{b}' for a, b in ribbon)
    svg.append(f'<polygon fill="{JOINT}" fill-opacity=".19" points="{coords}"/>')
    points = [(x(r), y(k)) for r, k in zip(radii, joint['spherical_mass'])]
    svg.append(_curve(points, JOINT))
    svg.extend(_marker(a, b, JOINT) for a, b in points)
    svg.append(_text(12, 21, '16% to 84% band', color=JOINT))
    svg.append('</g>')


# PUBLIC FUNCTIONS ************************************************************


def render(lens, joint):
    """Return the standalone SVG for the eleven-bin comparison."""
    truth = np.array(load(DATA / 'truth.json'))
    edges = load(DATA / 'weak.json')['edges']
    if len(truth) != 11 or any(len(row) != len(edges) for row in (truth, lens['kappa'], joint['kappa'])):
        raise ValueError('Check figure layout')
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1110 800" role="img">',
           '<title>Weak synthetic profile with and without projected velocities</title>',
           '<desc>Biweight centers, marginal intervals, residuals, precision and mass drops.</desc>',
           '<rect width="1110" height="800" fill="#FCFDFE"/>',
           f'<g font-family="Arial, sans-serif" fill="{INK}">',
           _text(28, 40, 'Synthetic cluster', 25, weight=700),
           _line(274, 34, 308, 34, INK, 2.5), _text(318, 40, 'Input κ', 18),
           _marker(446, 34, LENS), _text(460, 40, 'Lensing', 18),
           _marker(582, 34, JOINT), _text(596, 40, 'Lensing + velocities', 18),
           _text(1080, 40, 'Biweight estimates', 18, anchor='end', weight=700),
           _line(28, 61, 1080, 61)]
    _profiles(svg, edges, truth, lens, joint)
    _precision(svg, edges, lens, joint)
    _mass(svg, joint)
    return '\n'.join(svg + ['</g>', '</svg>', ''])


if __name__ == '__main__':
    profile = load(DATA / 'weak.json')
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(render(fit(profile, velocities=False), fit(profile)))
