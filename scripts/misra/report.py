# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Render one successful scan and an optional rule inventory without licensed descriptions."""
from pathlib import Path
import argparse
import re

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parents[2]
INK, MUTED, TEAL, LINE = '#152E43', '#496173', '#007067', '#D6E1E6'
PAPER, PALE = '#F6F9FA', '#E8F5F1'
CATEGORIES = ('Mandatory', 'Required', 'Advisory')


def load_scan(directory):
    """Require positive control evidence and the same source inventory as the scanner."""
    summary = (directory / 'summary.md').read_text()
    version = re.search(r'Cppcheck (\d+(?:\.\d+)+)', summary)
    if not version or (directory / 'results').read_bytes():
        raise ValueError('A clean scan and a recorded Cppcheck version are required')
    if ('Control finding 8.4 detected. No project suppressions.' not in summary or
            'Zero findings in the implemented subset.' not in summary):
        raise ValueError('Incomplete control or unexpected scan result')
    files = {line.split('::', 1)[1] for line in (directory / 'files.txt').read_text().splitlines()}
    expected = {str(p.relative_to(ROOT)) for p in (ROOT / 'lib/src').glob('*.c')}
    expected.add('bindings/typescript/bridge.c')
    if files != expected or files != set(re.findall(r'^- (.+)$', summary, re.M)):
        raise ValueError('File inventory and scan summary must match the checked sources')
    return version[1], sorted(files)


def load_catalogue(path):
    """Accept only the filtered identifier and category pairs from the manual job."""
    groups = {key: [] for key in CATEGORIES}
    seen = set()
    for line in path.read_text().splitlines():
        pair = re.fullmatch(r'(\d+\.\d+) (Mandatory|Required|Advisory)', line)
        if not pair or pair[1] in seen:
            raise ValueError('Invalid or repeated rule identifier')
        groups[pair[2]].append(pair[1])
        seen.add(pair[1])
    if not all(groups.values()):
        raise ValueError('Missing rule categories')
    return groups


def render(args):
    """Show the verified scan and its complete file inventory before the rule catalogue."""
    version, files = load_scan(args.analysis)
    groups = load_catalogue(args.catalogue)
    if not re.fullmatch(r'[0-9a-f]{40}', args.commit) or not args.run.isdecimal():
        raise ValueError('Invalid commit or workflow run')
    url = 'https://github.com/Biglup/cluster-mass-inversion/actions/runs/' + args.run
    pdf = Canvas(str(args.output), pagesize=(612, 792), pageCompression=1)
    pdf.setTitle('Cluster Mass Inversion | MISRA C:2012 automated scan')
    pdf.setAuthor('Biglup Labs')
    columns = 1
    if len(files) > 5 and all(pdf.stringWidth(path, 'Courier', 11) <= 206 for path in files):
        columns = 2
    first = 5 * columns
    capacity = 19 * columns
    continuations = range(first, len(files), capacity)
    pages = 2 + len(continuations)

    def label(x, y, value, size=11, color=INK, face='Helvetica'):
        if pdf.stringWidth(value, face, size) + x > 576:
            raise ValueError('Line exceeds available report width')
        pdf.setFont(face, size)
        pdf.setFillColor(HexColor(color))
        pdf.drawString(x, y, value)

    def block(y, height, fill):
        pdf.setFillColor(HexColor(fill))
        pdf.roundRect(42, y, 528, height, 6, stroke=0, fill=1)

    def page(number, title):
        pdf.drawImage(str(ROOT / 'assets/misra_c.png'), 522, 710, 48, 40, mask='auto')
        label(42, 741, 'BIGLUP LABS    /    CLUSTER MASS INVERSION', 10, TEAL, 'Helvetica-Bold')
        label(42, 700, title, 25, INK, 'Helvetica-Bold')
        label(42, 674, 'MISRA C:2012     /     Cppcheck ' + version + '     /     Open-source add-on', 11, MUTED)
        pdf.setStrokeColor(HexColor(LINE))
        pdf.line(42, 65, 570, 65)
        label(42, 44, 'GitHub Actions run ' + args.run, 10, TEAL, 'Helvetica-Bold')
        pdf.linkURL(url, (42, 39, 260, 58), relative=0)
        label(325, 44, 'Commit ' + args.commit[:12], 10, MUTED, 'Courier')
        counter = f'{number} / {pages}'
        label(558 - pdf.stringWidth(counter, 'Helvetica', 10), 44, counter, 10, MUTED)

    def inventory(start, count, top):
        """Read across each row and continue the file numbering across pages."""
        for i, path in enumerate(files[start:start + count]):
            row, column = divmod(i, columns)
            x = 54 + 264 * column
            y = top - 29 * row
            if column == 0:
                block(y - 8, 27, PAPER)
            label(x, y, f'{start + i + 1:02d}', 10, MUTED, 'Courier')
            label(x + 34, y, path, 11, INK, 'Courier')

    page(1, 'Automated scan results')
    block(549, 94, PALE)
    for x, value, caption in [(60, '0', 'Reported findings'), (231, str(len(files)), 'C translation units'),
                              (409, '0', 'Project suppressions')]:
        label(x, 591, value, 28, TEAL, 'Helvetica-Bold')
        label(x, 569, caption, 11, INK)
    label(42, 511, 'What the run established', 15, INK, 'Helvetica-Bold')
    label(42, 485, 'The control fixture triggered rule 8.4 as expected. The production scan then finished')
    label(42, 468, 'with an empty diagnostic log. The recorded inventory matches the source files below.')
    label(42, 427, 'Files analyzed', 15, INK, 'Helvetica-Bold')
    inventory(0, first, 390)
    label(42, 239, 'Scope and limitations', 15, INK, 'Helvetica-Bold')
    label(42, 214, 'The community add-on checks a subset of MISRA guidelines. A clean log cannot establish')
    label(42, 197, 'coverage for each rule, resolve manual directives or support a full compliance declaration.')
    label(42, 180, 'Independent guideline review and target-specific analysis remain open.')
    label(42, 131, 'SOURCE COMMIT', 9, TEAL, 'Helvetica-Bold')
    label(42, 110, args.commit, 11, INK, 'Courier')
    pdf.showPage()

    for number, start in enumerate(continuations, 2):
        page(number, 'Files analyzed (continued)')
        inventory(start, capacity, 628)
        pdf.showPage()

    page(pages, 'Rule catalogue')
    label(42, 628, f'The configured catalogue contains {sum(map(len, groups.values()))} rule identifiers.', 13, INK, 'Helvetica-Bold')
    label(42, 604, 'These categories describe the reference inventory. The scanner does not provide')
    label(42, 587, 'per-rule execution evidence. No individual rule is assigned a pass or fail here.')
    y = 542
    for category, ids in groups.items():
        label(42, y, f'{category}    /    {len(ids)}', 14, TEAL, 'Helvetica-Bold')
        y -= 28
        for i in range(0, len(ids), 11):
            if y < 82:
                raise ValueError('Expand the report layout for this catalogue')
            block(y-6, 19, PAPER)
            for j, number in enumerate(ids[i:i+11]):
                label(53 + 47 * j, y, number, 10, INK, 'Courier')
            y -= 21
        y -= 17
    pdf.showPage()
    pdf.save()


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for name in ('analysis', 'catalogue', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--run', required=True)
    parser.add_argument('--commit', required=True)
    render(parser.parse_args())
