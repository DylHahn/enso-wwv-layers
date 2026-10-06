"""Audit every DOI in the bibliography: fetch the record for each DOI from Crossref and compare its title with the
entry's title; for entries without a DOI, search Crossref by title + first author and report the best match.
Usage: python audit_bib_dois.py ../../adsaa/wwv_refs.bib"""
import os as _os, sys as _sys
_d = _os.path.dirname(_os.path.abspath(__file__))
while not _os.path.exists(_os.path.join(_d, "repo_paths.py")) and _d != _os.path.dirname(_d): _d = _os.path.dirname(_d)
_sys.path.insert(0, _d)
from repo_paths import RESULTS, GODAS_DIR, PAPER_ROOT, ANALYSIS
import re, sys, json, time, urllib.request, urllib.parse, difflib
path = sys.argv[1]
t = open(path).read()
def norm(x): return re.sub(r'[^a-z0-9]', '', re.sub(r'\\.|[{}]', '', x.lower()))
def get(u):
    for _ in range(3):
        try:
            return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'bibaudit (mailto:saewon.hahn@gmail.com)'}), timeout=40))['message']
        except Exception as e: err = e; time.sleep(2)
    return {'err': str(err)}
ents = {}
for m in re.finditer(r'@(\w+)\{([^,\s]+),', t):
    nxt = re.search(r'\n@', t[m.end():]); end = m.end() + nxt.start() if nxt else len(t)
    ents[m.group(2)] = t[m.start():end]
rows = []
for k, b in ents.items():
    ti = re.search(r'title=\{(.*?)\},\s*\n', b + '\n', re.S); ti = ti.group(1) if ti else ''
    au = re.search(r'author=\{(.*?)\}', b, re.S); au = au.group(1).split(' and ')[0].split(',')[0] if au else ''
    d = re.search(r'doi=\{([^}]*)\}', b); d = d.group(1) if d else None
    if d:
        r = get('https://api.crossref.org/works/' + urllib.parse.quote(d, safe='()<>:;/'))
        ct = (r.get('title') or [''])[0] if 'err' not in r else ''
        sim = difflib.SequenceMatcher(None, norm(ti)[:60], norm(ct)[:60]).ratio() if ct else 0
        rows.append((k, d, 'OK' if sim > 0.8 else 'TITLE MISMATCH' if ct else 'DOI NOT FOUND', ct[:70]))
    else:
        r = get('https://api.crossref.org/works?' + urllib.parse.urlencode({'query.bibliographic': ti + ' ' + au, 'rows': 1}))
        if 'err' in r or not r.get('items'): rows.append((k, None, 'no DOI; search failed', '')); continue
        it = r['items'][0]; ct = (it.get('title') or [''])[0]
        sim = difflib.SequenceMatcher(None, norm(ti)[:60], norm(ct)[:60]).ratio()
        rows.append((k, None, 'no DOI in bib; Crossref best match %s (sim %.2f)' % (it['DOI'], sim) if sim > 0.8 else 'no DOI in bib; no good match', ct[:60]))
for r in rows:
    if r[2] != 'OK': print('%-20s %-45s %s | %s' % r)
print('checked', len(rows), 'entries;', sum(r[2] == 'OK' for r in rows), 'DOIs verified OK')
