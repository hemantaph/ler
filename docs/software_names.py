"""Render scientific package names in documentation prose as Sphinx inline literals."""
import re
from html.parser import HTMLParser

from sphinx.jinja2glue import BuiltinTemplateLoader


# Package names only. In particular, ler is the package and LeR is a class.
SOFTWARE = re.compile(
    r"\b(?:ler|gwsnr|(?i:lenstronomy|bilby|pycbc|lalsimulation|lalsuite|"
    r"numpy|scipy|numba|astropy|matplotlib|pandas|jax|tensorflow|keras|dill|"
    r"gwpopulation|gwcosmo))\b(?:\.[A-Za-z_]\w*)*"
)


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
        if (tag in {"pre", "code", "kbd", "samp", "script", "style", "svg", "math", "textarea"}
                or {"math", "sig", "mermaid", "highlight", "ler-display-name"}.intersection(classes)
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
