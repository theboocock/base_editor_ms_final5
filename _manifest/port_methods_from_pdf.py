import re, pathlib, sys
sp = pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '.')
cmap = {int(a): b for a, b in (l.split('\t') for l in (sp/'citemap.txt').read_text().split('\n') if l)}
x = (sp/'bbox.xml').read_text()

WORD = re.compile(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">([^<]*)</word>')
def unesc(s):
    return (s.replace('&amp;','&').replace('&lt;','<').replace('&gt;','>')
             .replace('&quot;','"').replace('&apos;',"'"))

blocks = []
for bm in re.finditer(r'<block[^>]*>(.*?)</block>', x, flags=re.S):
    lines = []
    for lm in re.finditer(r'<line[^>]*>(.*?)</line>', bm.group(1), flags=re.S):
        ws = [(float(a), float(b), float(c), float(d), unesc(t))
              for a, b, c, d, t in WORD.findall(lm.group(1))]
        if ws: lines.append(ws)
    if lines: blocks.append(lines)

def is_sup(w):  return (w[3] - w[1]) < 9.5
def render(ws):
    out = []
    for w in ws:
        t = w[4]
        if is_sup(w) and re.fullmatch(r'[\d,–—-]+', t):
            nums = [int(n) for n in re.findall(r'\d{1,3}', t)]
            ks = [cmap[n] for n in nums if n in cmap]
            if ks:
                if out: out[-1] = out[-1].rstrip()
                out.append('[' + '; '.join('@'+k for k in ks) + ']')
                continue
        out.append(t)
    return re.sub(r'\s+([.,;:\)])', r'\1', ' '.join(out))

TOP = {"materials and methods","strains and plasmids","pooled screens","individual strain assays",
       "variant annotation","base-editor variant effect estimation","variant-level analyses",
       "noncoding variant analyses","gene-level analysis"}
# locate the Methods block range
start = end = None
for i, b in enumerate(blocks):
    flat = ' '.join(w[4] for ln in b for w in ln)
    if start is None and flat.strip().lower().startswith('materials and methods'): start = i
    if start is not None and re.match(r'^Figure S1\.', flat.strip()): end = i; break
if end is None: end = len(blocks)

out = []
for b in blocks[start:end]:
    txt = render([w for ln in b for w in ln]).strip()
    if not txt: continue
    if re.fullmatch(r'\d{1,3}', txt): continue                       # page number
    first = ' '.join(w[4] for w in b[0]).strip()
    head = (len(b) == 1 and len(first) <= 62 and len(first.split()) <= 8
            and re.match(r'^[A-Z]', first) and not first.endswith(('.', ',', ';', ':')))
    if head:
        lvl = '#' if first.lower() == 'materials and methods' else ('##' if first.lower() in TOP else '###')
        out += [f'{lvl} {first}', '']
    else:
        out += [txt, '']
print('\n'.join(out))
