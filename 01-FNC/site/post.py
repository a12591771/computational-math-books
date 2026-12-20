from pathlib import Path
import json,shutil
h=Path('book/_build/html')
if not h.exists():
    print([(str(p),p.is_dir()) for p in Path('book/_build').glob('*')]);raise SystemExit('missing HTML output')
print('HTML',len(list(h.rglob('*.html'))),'JSON',len(list(h.rglob('*.json'))),'root',sorted(p.name for p in h.iterdir())[:25]);print('configs',[str(p) for p in h.rglob('config*.json')][:8]);assert (h/'index.html').is_file()
for c in [h/'config.json',Path('book/_build/site/content/config.json'),*h.rglob('config*.json')]:
    if not c.is_file():continue
    data=json.loads(c.read_text());
    if data.get('projects'):
        slugs=[p['slug'] for p in data['projects'][0]['pages'] if p.get('slug')]; print('FNC',len(set(slugs))+1);assert len(set(slugs))==154;break
else:
    assert len(list(h.rglob('*.html')))>=155 or len(list(h.rglob('*.json')))>=155,'incomplete contents'
script=Path('01-FNC/site/reader.js').read_text();(h/'reader.js').write_text(script)
for p in h.rglob('*.html'):
    s=p.read_text(); s=s.replace('</head>','<meta name="robots" content="noindex"><script defer src="/computational-math-books/reader.js"></script></head>');p.write_text(s)
# Preserve bookmarked language shortcuts, including links in the original preface.
for lang,target in [('julia','setup'),('matlab','setup-1'),('python','setup-2')]:
    assert any((h/p).exists() for p in [target+'.html',target+'/index.html']),target
    (h/(lang+'.html')).write_text(f'<meta charset="utf-8"><meta http-equiv="refresh" content="0;url=./{target}"><a href="./{target}">{lang}</a>')
(h/'.nojekyll').touch()
