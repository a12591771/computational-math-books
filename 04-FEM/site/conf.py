project='有限元：分析与实现 · 非官方中文研读版'
copyright='2014–2026 David A. Ham and Colin J. Cotter'
release=version='2026.0'
language='zh_CN'
extensions=['sphinx.ext.mathjax','sphinx_design','sphinxcontrib.proof','sphinxcontrib.bibtex','sphinxcontrib.youtube']
pygments_style='sphinx'
html_theme='finite_element'
html_theme_path=['_themes']
html_static_path=['_static']
html_show_sourcelink=False
html_copy_source=False
numfig=True
bibtex_bibfiles=['refs.bib']
proof_theorem_types={'algorithm':'算法','conjecture':'猜想','corollary':'推论','definition':'定义','example':'例','lemma':'引理','observation':'观察','proof':'证明','property':'性质','theorem':'定理','exercise':'习题'}
html_css_files=['reader.css']
html_js_files=['reader.js']
html_title=project
mathjax3_config={'tex':{'maxBuffer':51200},'options':{'enableMenu':True}}

# Sphinx numbers the first ID. Put the explicit RST label before auto IDs.
def use_explicit_ids(app, tree):
    from sphinxcontrib.proof import NumberedStatementNode
    import re
    for node in tree.findall(NumberedStatementNode):
        node['ids'].sort(key=lambda s: bool(re.fullmatch(r'id\d+',s)))

def skip_missing_assets(app, pagename, templatename, context, doctree):
    for key in ('css_files','script_files'):
        context[key]=[x for x in context[key] if getattr(x,'filename',x) not in ('_static/proof.css','_static/proof.js')]

def statement_title(node):
    from sphinxcontrib.proof import title_getter
    return title_getter(node) or proof_theorem_types[node['thmtype']]

def include_untitled(app):
    from sphinxcontrib.proof import NumberedStatementNode
    domain=app.env.get_domain('std')
    domain.enumerable_nodes[NumberedStatementNode]=('proof',statement_title)

def setup(app):
    app.connect('builder-inited',include_untitled)
    app.connect('doctree-read',use_explicit_ids,priority=100)
    app.connect('html-page-context',skip_missing_assets)