# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Regenerate the README figure with the installed cmi package and synthetic fixtures."""
from pathlib import Path
from math import log10
import json

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'testdata'
OUTPUT = ROOT / 'docs/figures/profile.svg'


def render(lens, joint):
    truth = json.loads((DATA / 'truth.json').read_text())
    edges = json.loads((DATA / 'weak.json').read_text())['edges']
    ink, teal, rust, rule = '#182D44', '#007571', '#B14919', '#D8DFE5'
    ratios = [100 * (1 - j / l) for j, l in zip(joint['sigma'], lens['sigma'])]
    if len(truth) != 11 or min(ratios) < -5 or max(ratios) > 20:
        raise ValueError('Check figure range and fixture layout')
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 980 595" role="img">',
           '<title>Synthetic radial convergence and change in posterior spread</title>',
           '<rect width="980" height="595" rx="14" fill="#FBFCFE"/>',
           f'<g font-family="Arial, sans-serif" fill="{ink}">']

    def text(x, y, label, size=15, color=ink, anchor='start', weight=400):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                   f'text-anchor="{anchor}" font-weight="{weight}">{label}</text>')

    def line(x, y, end_x, end_y, color=rule, width=1):
        svg.append(f'<line x1="{x}" y1="{y}" x2="{end_x}" y2="{end_y}" '
                   f'stroke="{color}" stroke-width="{width}"/>')

    text(40, 43, 'Radial convergence', 24, weight=700)
    text(940, 42, 'SYNTHETIC   /   11 BINS', 14, teal, 'end', 700)
    text(40, 75, 'Dimensionless κ   ·   logarithmic scale', 15)
    for x, color, label in [(470, ink, 'Input truth'), (612, rust, 'Lensing'), (735, teal, 'Lensing + velocities')]:
        line(x, 70, x + 25, 70, color, 3)
        text(x + 33, 75, label)
    for i, value in enumerate(['0.2', '0.1', '0.05', '0.02', '0.01', '0.005', '0.002', '0.001']):
        y = round(108 + 103 * log10(.2 / float(value)), 2)
        line(90, y, 940, y)
        text(77, y + 5, value, 14, anchor='end')
    for offset, color, values in [(0, ink, truth), (-5, rust, lens['kappa']), (5, teal, joint['kappa'])]:
        points = [(115 + i * 80 + offset, round(108 + 103 * log10(.2 / k), 2))
                  for i, k in enumerate(values)]
        if any(y < 108 or y > 346 for x, y in points):
            raise ValueError('Check convergence range')
        coords = ' '.join(f'{x},{y}' for x, y in points)
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{coords}"/>')
        for x, y in points:
            svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{color}"/>')
    text(40, 390, 'Reduction in posterior standard deviation', 19, weight=700)
    text(940, 390, 'Positive values mean less spread', 14, anchor='end')
    line(90, 495, 940, 495, ink)
    for i, change in enumerate(ratios):
        x = 115 + i * 80
        y = round(495 - change * 4.65, 2)
        color = teal if change >= 0 else rust
        svg.append(f'<rect x="{x-21}" y="{min(y,495)}" width="42" height="{abs(495-y):.2f}" fill="{color}"/>')
        text(x, y - 8 if change >= 0 else y + 17, f'{change:+.1f}%', 14, color, 'middle', 700)
        text(x, 543, f'{edges[i]:.2f}', 14, anchor='middle')
    text(514, 574, 'Outer bin radius (Mpc/h)', 16, anchor='middle', weight=700)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text('\n'.join(svg + ['</g>', '</svg>', '']))


if __name__ == '__main__':
    from cmi import fit, load

    profile = load(DATA / 'weak.json')
    render(fit(profile, velocities=False), fit(profile))
