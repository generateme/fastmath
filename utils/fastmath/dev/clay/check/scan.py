"""Mechanical checks of the pre-review checklist (Topics/Fastmath/Book/Pre-review Checklist.md in the vault).

Usage (repository root, after a full render):  python3 utils/fastmath/dev/clay/check/scan.py clay docs/clay

Rendered pages (docs dir, html):
  untitled   - "Book chart without :title" notes printed into a page
  leaked     - vars printed into a page (#'ns/name), e.g. a hidden defn-
  uncovered  - the "Not covered" warning
Sources (clay dir, .clj):
  italic     - italic cross-reference candidates (*Capitalised words*), should be links
  hidden-defn- - ^:kindly/hide-code followed by defn- (prints its var)
  columns    - :columns above 3 (small multiples use at most 3)

Prints every hit as "check  file:line  text" and a summary line per check. Reading checks are not covered here.
"""
import os
import re
import sys

clay_dir, docs_dir = sys.argv[1], sys.argv[2]
hits = {k: [] for k in ['untitled', 'leaked', 'uncovered', 'italic', 'hidden-defn-', 'columns']}

for f in sorted(os.listdir(docs_dir)):
    if not f.endswith('.html'):
        continue
    text = open(os.path.join(docs_dir, f)).read()
    for n in range(text.count('Book chart without :title')):
        hits['untitled'].append((f, '', ''))
    for m in re.finditer(r"#(?:'|&#39;)([A-Za-z_.\-]+/[A-Za-z0-9_\-?!*]+)", text):
        hits['leaked'].append((f, '', m.group(1)))
    if 'Not covered' in text:
        hits['uncovered'].append((f, '', ''))

italic = re.compile(r'(?<![*\w])\*[A-Z][A-Za-z ,\-]+\*(?![*\w])')
for root, _, files in os.walk(clay_dir):
    for f in sorted(files):
        if not f.endswith('.clj'):
            continue
        path = os.path.join(root, f)
        lines = open(path).read().split('\n')
        for i, line in enumerate(lines):
            for m in italic.finditer(line):
                hits['italic'].append((path, i + 1, m.group(0)))
            if line.strip().startswith('(defn- ') and i > 0 and 'kindly/hide-code' in lines[i - 1]:
                hits['hidden-defn-'].append((path, i + 1, line.strip()[:60]))
            for m in re.finditer(r':columns\s+(\d+)', line):
                if int(m.group(1)) > 3:
                    hits['columns'].append((path, i + 1, m.group(0)))

for check, items in hits.items():
    for where, line, text in items:
        print(f"{check:13} {where}{':' + str(line) if line else ''}  {text}")
for check, items in hits.items():
    print(f"{check:13} {len(items)}")
