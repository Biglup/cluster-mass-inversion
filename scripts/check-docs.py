# Author: Angel Castillo <angel.castillob@protonmail.com>
# Copyright 2026 Biglup Labs
# SPDX-License-Identifier: Apache-2.0

"""Verify local Markdown links and run the C, Python and TypeScript examples offline."""

from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
SOURCE = 'https://github.com/Biglup/cluster-mass-inversion/blob/main/'
LINK = re.compile(r'\]\(([^)]+)\)|(?:href|src)="([^"]+)"')
BLOCK = re.compile(r'^```(python|ts|c)\n(.*?)^```$', re.M | re.S)


def documents():
    """Collect the project guides without descending into generated package directories."""
    for pattern in ('*.md', 'bindings/README.md', 'bindings/*/README.md', 'docs/*.md', 'testdata/README.md'):
        yield from sorted(ROOT.glob(pattern))


def check_links(path, content):
    """Resolve relative links, embedded images and source links in package descriptions."""
    count = 0
    for markdown, html in LINK.findall(content):
        link = markdown or html
        url = urlsplit(link.removeprefix(SOURCE))
        if url.scheme or url.netloc:
            continue
        base = ROOT if link.startswith(SOURCE) else path.parent
        target = (base / unquote(url.path)).resolve() if url.path else path
        if not target.is_relative_to(ROOT) or not target.exists():
            raise SystemExit(f'{path}: unresolved link {link}')
        if url.fragment and target.suffix == '.md':
            headings = re.findall(r'^#+ (.+)$', target.read_text(), re.M)
            anchors = [re.sub(r'[^\w -]', '', title.lower()).replace(' ', '-') for title in headings]
            if unquote(url.fragment) not in anchors:
                raise SystemExit(f'{path}: unresolved heading {link}')
        count += 1
    return count


def examples(consumer):
    """Run consecutive blocks of a guide together when they share inputs."""
    links = 0
    counts = dict(python=0, ts=0, c=0)
    modules = []
    for index, path in enumerate(documents()):
        content = path.read_text()
        links += check_links(path, content)
        snippets = BLOCK.findall(content)
        for language in counts:
            blocks = [code for kind, code in snippets if kind == language]
            if not blocks:
                continue
            counts[language] += len(blocks)
            print(f'{path.relative_to(ROOT)} ({language})', flush=True)
            name = consumer / f'doc{index}'
            if language == 'ts':
                for part, code in enumerate(blocks):
                    module = consumer / f'{name.stem}_{part}.ts'
                    module.write_text(code)
                    modules.append(module)
            elif language == 'python':
                name.with_suffix('.py').write_text('\n'.join(blocks))
                subprocess.run([sys.executable, name.with_suffix('.py')], cwd=consumer, check=True)
            else:
                source = name.with_suffix('.c')
                source.write_text('\n'.join(blocks))
                subprocess.run(['cc', '-std=c11', '-Werror', '-Wall', '-ffp-contract=off', '-Ilib/include',
                                source, *sorted(Path('lib/src').glob('*.c')), '-lm', '-o', name], check=True)
                subprocess.run([name], check=True)
    if not links or not all(counts.values()):
        raise SystemExit('Missing documentation links or examples')
    subprocess.run(['tsc', '--strict', '--module', 'es2022', '--moduleResolution', 'node',
                    '--target', 'es2020', *modules], cwd=consumer, check=True)
    for module in modules:
        subprocess.run(['node', module.with_suffix('.js')], cwd=consumer, check=True)
    print(f'Verified {links} local links and examples {counts}')


if __name__ == '__main__':
    examples(Path(sys.argv[1]).resolve())
