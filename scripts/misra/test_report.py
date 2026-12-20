"""Exercise the report against CI diagnostics with a synthetic three-rule catalogue."""
# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, main
import shutil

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

    def test_clean_scan(self):
        render(self.args)
        self.assertTrue(self.args.output.read_bytes().startswith(b'%PDF-'))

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
