"""Broken internal links of the rendered book.

Usage (repository root):  python3 utils/fastmath/dev/clay/check/links.py docs/clay

Checks every href of every html file in the directory: a missing target file or a missing anchor (`id`) in the
target is reported. External links, site libraries, css and js are skipped. Prints "N broken" and the first 20.
"""
import html
import os
import re
import sys

d = sys.argv[1]
files = [f for f in os.listdir(d) if f.endswith('.html')]
ids = {f: set(re.findall(r'id="([^"]+)"', open(os.path.join(d, f)).read())) for f in files}
bad = []
for f in files:
    for h in re.findall(r'href="([^"]+)"', open(os.path.join(d, f)).read()):
        h = html.unescape(h)
        if h.startswith(('http', 'mailto', 'javascript', 'site_libs')) or h.endswith(('.css', '.js')):
            continue
        path, _, frag = h.partition('#')
        target = path or f
        if path and not os.path.exists(os.path.join(d, path)):
            bad.append((f, h))
            continue
        if frag and target in ids and frag not in ids[target]:
            bad.append((f, h))
print(len(bad), "broken")
for b in bad[:20]:
    print(b)
