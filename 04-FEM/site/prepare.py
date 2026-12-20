import shutil,zipfile,sys,re
from pathlib import Path as P
base=P('04-FEM');target=P(sys.argv[1]); target.mkdir(parents=True,exist_ok=True)
with zipfile.ZipFile(base/'source.zip') as z:
 for f in z.namelist():
  if '/doc/source/' not in f or f.endswith('/'):continue
  rel=P(f.split('/doc/source/',1)[1]);assert not rel.is_absolute() and '..' not in rel.parts
  if rel.suffix in ('.py','.rst','.pdf') or rel.name=='conf.py':continue
  out=target/rel;out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(z.read(f))
assert z.comment == b'fd4f04858902451cec08dc97cd5de4f4d9aa863e'
external = {
    'fe_utils':'https://finite-element.github.io/fe_utils.html',
    'fons:terminal':'https://imperial-fons-computing.github.io/terminal.html',
    'fons:git-hash':'https://imperial-fons-computing.github.io/git.html#git-hash',
    'pop:issue-report':'https://object-oriented-python.github.io/a1_help.html#issue-report',
    'pop:installation':'https://object-oriented-python.github.io/installation.html',
    'pop:a2_git':'https://object-oriented-python.github.io/a2_git.html',
    'terminal-vscode':'https://imperial-fons-computing.github.io/terminal.html#terminal-vscode',
    'debugging':'https://object-oriented-python.github.io/8_debugging.html#debugging',
}
def link(m):
    key=m[2]; title=m[1] or key
    if key not in external:return m[0]
    return f'`{title} <{external[key]}>`__'

for f in (base/'zh_CN').glob('*.rst'):
    s=f.read_text()
    s=re.sub(r'(?m)^([ \t]*)([-=~^*+.]{3,}) *$',lambda m:m[1]+m[2][0]*130,s)
    s=re.sub(r'(?<=[一-鿿])(?=:[\w:]+:`)',' ',s)
    s=re.sub(r'(?<=\S)(`_{1,2})(?=[一-鿿（])',r'\1 ',s)
    s=re.sub(r'(?<=[一-鿿])(?=`[^`\n]+? <http)',' ',s)
    s=re.sub(r'(?<!\*)(\*{1,2})([一-鿿][^*`\n]{0,80}?)\1(?!\*)',lambda m:(' ' if m.start() and s[m.start()-1].isalnum() else '')+m[0]+' ',s)
    s=re.sub(r'(:[\w:]+:`[^`]+`)(?=[一-鿿（])',r'\1 ',s)
    s=re.sub(r':(?:doc|ref):`(?:([^`<>]+?)\s*<)?([\w:-]+)>?`',link,s)
    s=s.replace(' <fe_utils>',' <https://finite-element.github.io/fe_utils.html>')
    s=s.replace('<_static/','<https://finite-element.github.io/_static/').replace('ipython3\n','python\n')
    s=s.replace('<iframe ', '<iframe loading="lazy" ')
    if f.stem=='L2_fespaces':
        lines=s.splitlines(True)
        for i in range(1,len(lines)):
            if lines[i-1].startswith('   #. ') and re.match(r'^   [一-鿿]',lines[i]):lines[i]='   '+lines[i]
        s=''.join(lines)
    (target/f.name).write_text(s)
shutil.copyfile(base/'site/conf.py',target/'conf.py')
for name in ['reader.css','reader.js']:
    shutil.copyfile(base/'site'/name,target/'_static'/name)
layout=target/'_themes/finite_element/layout.html'
s=layout.read_text().replace('{% block extrahead %}','{% block extrahead %}\n<meta name="robots" content="noindex">')
a=s.index('  <div id="access">');end=s.index('</div><!-- #wrapper -->',a)
s=s[:a]+"""  <nav class="femnav" aria-label="阅读导航">
    <a href="index.html">中文目录</a><a href="search.html">搜索</a><a href="../">FNC</a>
    <a id="original" href="https://finite-element.github.io/{{ pagename }}.html" lang="en">English ↗</a>
    <a href="https://github.com/finite-element/finite-element-course">GitHub</a>
  </nav>
  <div class="notice">非官方中文研读版 · 仅供个人学习。原著归 David A. Ham 与 Colin J. Cotter 等权利人所有。<a href="https://github.com/a12591771/computational-math-books/issues/new">如有侵权，请联系删除</a>。</div>
"""+s[end:].replace('{% block relbar2 %}{% endblock %}', '')+"""
{% block relbar2 %}<nav class="turn">{% if prev %}<a href="{{ prev.link|e }}">← 上一页</a>{% endif %}<a href="index.html">目录</a>{% if next %}<a href="{{ next.link|e }}">下一页 →</a>{% endif %}</nav>{% endblock %}
"""
layout.write_text(s)