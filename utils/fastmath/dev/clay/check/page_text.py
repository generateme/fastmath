"""Text of a rendered book page, for reading it in a terminal.

Usage (repository root):  python3 utils/fastmath/dev/clay/check/page_text.py docs/clay/kernels.vector.html

Drops scripts, styles and navigation; images become [IMG]; table cells are separated by " | ".
"""
import html
import re
import sys

s = open(sys.argv[1]).read()
s = re.sub(r'(?s)<script.*?</script>|<style.*?</style>', '', s)
s = re.sub(r'(?s)<nav.*?</nav>', '', s)
s = re.sub(r'<img[^>]*>', '[IMG]', s)
s = re.sub(r'</(p|div|h\d|li|tr|pre)>', '\n', s)
s = re.sub(r'<t[dh][^>]*>', ' | ', s)
s = re.sub(r'<[^>]+>', '', s)
s = html.unescape(s)
s = re.sub(r'\n\s*\n+', '\n', s)
print(s)
