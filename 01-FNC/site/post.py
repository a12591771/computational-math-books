from pathlib import Path
import json
h=Path('book/_build/html'); config=json.loads((h/'config.json').read_text());pr=config['projects'][0]
slugs=[p['slug'] for p in pr['pages'] if p.get('slug')]; print('FNC content',len(slugs)+1,'HTML',len(list(h.rglob('*.html'))));assert len(set(slugs))==154, 'incomplete contents'
script=Path('01-FNC/site/reader.js').read_text();(h/'reader.js').write_text(script)
for p in h.rglob('*.html'):
    s=p.read_text(); s=s.replace('</head>','<meta name="robots" content="noindex"><script defer src="/computational-math-books/reader.js"></script></head>');p.write_text(s)
(h/'.nojekyll').touch()
