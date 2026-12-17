"""Render scientific package names in documentation prose as Sphinx inline literals."""
import re
from html.parser import HTMLParser

from docutils import nodes
from sphinx.jinja2glue import BuiltinTemplateLoader


# Package names only. In particular, ler is the package and LeR is a class.
SOFTWARE = re.compile(
    r"\b(?:ler|gwsnr|(?i:lenstronomy|bilby|pycbc|lalsimulation|lalsuite|"
    r"numpy|scipy|numba|astropy|matplotlib|pandas|jax|tensorflow|keras|dill|"
    r"gwpopulation|gwcosmo))\b(?:\.[A-Za-z_]\w*)*"
)


def plain_package_headings(app, doctree):
    for heading in doctree.findall(lambda node: isinstance(node, (nodes.title, nodes.rubric))):
        for literal in list(heading.findall(nodes.literal)):
            if SOFTWARE.fullmatch(literal.astext()):
                literal.replace_self(nodes.inline("", literal.astext(), **literal.attributes))

def link_notebook_contents(app, doctree, docname):
    if not docname.startswith("examples/"):
        return
    headings = list(doctree.findall(nodes.title))
    contents = next((h.parent for h in headings if h.astext() == "Table of Contents"), None)
    if contents is None:
        return
    def key(text):
        return re.sub(r"[^a-z0-9]", "", text.lower())
    for listing in contents.children:
        if not isinstance(listing, (nodes.bullet_list, nodes.enumerated_list)):
            continue
        for item in listing.findall(nodes.list_item):
            paragraph = item.children[0]
            if list(paragraph.findall(nodes.reference)):
                continue
            label = key(paragraph.astext())
            target = next((h for h in headings if key(h.astext()).startswith(label)), None)
            if target is not None and target.parent["ids"]:
                children = list(paragraph.children)
                paragraph.children = []
                paragraph += nodes.reference("", "", *children, refid=target.parent["ids"][0])


class SoftwareNames(HTMLParser):
    """Mark up visible prose without reserializing HTML or changing attributes."""

    def __init__(self, html):
        super().__init__(convert_charrefs=False)
        self.in_body = False
        self.protected = []
        self.edits = []
        self.line_offsets = [0] + [m.end() for m in re.finditer("\n", html)]
        self.feed(html)
        self.close()

    def handle_starttag(self, tag, attrs):
        if tag == "body":
            self.in_body = True
        classes = dict(attrs).get("class", "").split()
        if (tag in {"h1", "h2", "h3", "h4", "h5", "h6",
                    "pre", "code", "kbd", "samp", "script", "style", "svg", "math", "textarea"}
                or {"math", "sig", "mermaid", "highlight", "ler-display-name", "rubric"}.intersection(classes)
                or self.protected and tag == self.protected[-1]):
            self.protected.append(tag)

    def handle_endtag(self, tag):
        if self.protected and tag == self.protected[-1]:
            self.protected.pop()
        if tag == "body":
            self.in_body = False

    def handle_data(self, data):
        if not self.in_body or self.protected:
            return
        line, column = self.getpos()
        offset = self.line_offsets[line - 1] + column
        for match in SOFTWARE.finditer(data):
            self.edits.append((offset + match.start(), offset + match.end()))


class SoftwareNameTemplates(BuiltinTemplateLoader):
    """Include prose supplied by notebooks, AutoAPI and Sphinx's own templates."""

    def render(self, template, context):
        html = super().render(template, context)
        if not template.endswith(".html"):
            return html
        chunks = []
        previous = 0
        for start, end in SoftwareNames(html).edits:
            chunks.extend((html[previous:start], '<code class="docutils literal notranslate">',
                           html[start:end], "</code>"))
            previous = end
        chunks.append(html[previous:])
        return "".join(chunks)
