from pathlib import Path as P
import re,json,yaml,shutil
src=P('book'); b=src; base=P('01-FNC/zh_CN')
d=yaml.safe_load((src/'myst.yml').read_text());files=re.findall(r'- file: (\S+)',(src/'myst.yml').read_text());print(len(files),len(list(base.rglob('*.md'))));assert all((base/x).exists() for x in files)
for p in files:
 s=(base/p).read_text();en=(src/p).read_text();f=b/p
 if en.startswith('---\n') and s.startswith('---\n'):
  s=re.sub(r'\A---\n.*?\n---(?=\n)',lambda m:re.match(r'---\n.*?\n---',en,re.S)[0],s,count=1,flags=re.S)
 if p=='home.md':
  s=re.sub('(?m)^#{1,2} .*$','## 数值计算基础',s,count=1)
  s=re.sub('(?m)^(## .*)$',lambda m:m[0]+'\n\n**非官方中文研读版** · Tobin A. Driscoll & Richard J. Braun · [英文原站](https://fncbook.com/) · [版权联系](https://github.com/a12591771/computational-math-books/issues/new)\n\n仅供个人学习与研究。原著版权归原作者及相关权利人所有；如有侵权，请联系删除。',s,count=1)
 f.write_text(s)
site=d['site'];site.pop('domains',None);site['options'].pop('analytics_plausible',None);site['actions']=[dict(title='English',url='https://fncbook.com/'),dict(title='反馈',url='https://github.com/a12591771/computational-math-books/issues')];site['title']=d['project']['title']='数值计算基础 · 非官方中文研读版';d['project']['description']='FNC · Tobin A. Driscoll & Richard J. Braun';d['project']['github']='https://github.com/a12591771/computational-math-books';d['project'].pop('id',None)
for node in d['project']['toc']:
 if 'title' in node and node.get('children'):
  file=node['children'][0].get('file','');m=re.match(r'chapter(\d+)/',file)
  if m:
   header=re.search('(?m)^# (.*)',(b/file).read_text());node['title']=m[1]+'. '+(re.sub(r'^\d+\.\s*','',header[1]) if header and header[1] not in ['概述','概览','简介'] else node['title'].split('. ',1)[-1])
def headings(nodes):
    for item in nodes:
        if 'title' in item:
            item['title']={'Preface':'前言','Appendices':'附录','Overview':'概述','Julia codes':'Julia 代码','Python codes':'Python 代码','MATLAB codes':'MATLAB 代码'}.get(item['title'],item['title'])
        headings(item.get('children',[]))
headings(d['project']['toc'])
# The three appendices share the filename setup.md. MyST disambiguates them in TOC order.
for item in site['nav']:
    item['url']={'Julia':'/setup','MATLAB':'/setup-1','Python':'/setup-2'}[item['title']]
(b/'myst.yml').write_text(yaml.safe_dump(d,allow_unicode=True,sort_keys=False))
