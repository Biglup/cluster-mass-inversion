# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Exercise the report against CI diagnostics with a synthetic three-rule catalogue."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, main
from unittest.mock import patch
import shutil

from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfgen.canvas import Canvas

from report import render


class ReportTests(TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        directory = Path(work.name)
        self.args = SimpleNamespace(
            analysis=directory / 'scan',
            catalogue=directory / 'catalogue',
            output=directory / 'preview.pdf',
            commit='1' * 40,
            run='100',
        )
        shutil.copytree(Path(__file__).parent / '.results', self.args.analysis)
        self.args.catalogue.write_text('1.1 Required\n1.2 Advisory\n1.3 Mandatory\n')

    def check_inventory(self, files, expected_pages=None):
        """Check the labels and available space while drawing a real PDF."""
        labels = []
        draw = Canvas.drawString

        def record(pdf, x, y, value):
            """Capture each label on its actual page."""
            labels.append((pdf.getPageNumber(), x, y, value))
            draw(pdf, x, y, value)

        with patch.object(Canvas, 'drawString', record):
            render(self.args)
        self.assertTrue(self.args.output.read_bytes().startswith(b'%PDF-'))
        pages = labels[-1][0]
        if expected_pages is not None:
            self.assertEqual(pages, expected_pages)
        self.assertEqual([(p, v) for p, x, y, v in labels if y == 44 and x > 500],
                         [(p, f'{p} / {pages}') for p in range(1, pages + 1)])
        self.assertIn((1, 42, 239, 'Scope and limitations'), labels)
        self.assertIn((pages, 42, 700, 'Rule catalogue'), labels)
        paths = [(p, x, y, v) for p, x, y, v in labels if v.endswith('.c')]
        self.assertEqual([v for p, x, y, v in paths], files)
        for i, (p, x, y, path) in enumerate(paths, 1):
            self.assertLess(p, pages)
            self.assertIn((p, x - 34, y, f'{i:02d}'), labels)
            self.assertGreaterEqual(y, 270 if p == 1 else 82)
            self.assertLessEqual(y, 390 if p == 1 else 628)
            right = x + stringWidth(path, 'Courier', 11)
            self.assertLessEqual(right, 576)
            for other, left, baseline, value in paths[:i - 1]:
                if other == p and abs(y - baseline) < 15:
                    self.assertLessEqual(left + stringWidth(value, 'Courier', 11), x - 34)

    def test_clean_scan(self):
        """Retain every translation unit from the production scan."""
        inventory = (self.args.analysis / 'files.txt').read_text().splitlines()
        files = sorted({line.split('::', 1)[1] for line in inventory})
        self.check_inventory(files)

    def test_inventory_pages(self):
        """Cover the first and subsequent page boundaries for short and long paths."""
        for count, pages in [(5, 2), (6, 2), (8, 2), (10, 2), (11, 3), (49, 4)]:
            files = [f'lib/src/source_{i:02d}.c' for i in range(count)]
            with self.subTest(count=count), patch('report.load_scan', return_value=('2.13', files)):
                self.check_inventory(files, pages)
        files = [f'lib/src/long_translation_unit_name_{i}.c' for i in range(6)]
        with patch('report.load_scan', return_value=('2.13', files)):
            self.check_inventory(files, 3)

    def test_diagnostic_rejected(self):
        (self.args.analysis / 'results').write_text('unexpected finding')
        with self.assertRaises(ValueError):
            render(self.args)

    def test_partial_inventory_rejected(self):
        (self.args.analysis / 'files.txt').write_text('model.a1::lib/src/model.c\n')
        with self.assertRaises(ValueError):
            render(self.args)

    def test_failed_probe_rejected(self):
        (self.args.analysis / 'summary.md').write_text('Cppcheck 2.13.0\n')
        with self.assertRaises(ValueError):
            render(self.args)

    def test_repeated_rule_rejected(self):
        with self.args.catalogue.open('a') as stream:
            stream.write('1.1 Required\n')
        with self.assertRaises(ValueError):
            render(self.args)


if __name__ == '__main__':
    main()
