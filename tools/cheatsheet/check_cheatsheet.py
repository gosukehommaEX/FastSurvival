"""Static checks of the cheat sheet of FastSurvival.

Usage (from the package root):
    python3 -B tools/cheatsheet/check_cheatsheet.py [--self-check]

The page is pkgdown/assets/cheatsheet/FastSurvival_cheatsheet.html. Its code
is run by tools/cheatsheet/build_cheatsheet_figures.R; this script checks
  1. that the tags are balanced, and that the page is ASCII with LF ends;
  2. that the links to the reference pages and the articles of the site have
     a help page (man/*.Rd) or a vignette (vignettes/*.Rmd), and that every
     vignette is linked;
  3. that the functions named in the text (<code>name()</code>) are exported
     or are among the known functions of R, and that every exported function
     has a link to its help page;
  4. that the arguments and columns named in the text (<code>name</code>)
     are arguments (\\item of \\arguments in man/*.Rd) or are listed in
     NAMES (columns and objects of the sheet), and that the names ending in
     .* are the beginning of an argument;
  5. that the values of stat are those of analysis_fast();
  6. that every figure has a code block marked data-figure and a PNG file,
     and the other way round;
  7. that no line of code is longer than MAX_WIDTH characters.
With --self-check, an error of each kind is planted into a copy of the page,
and each must be reported.
"""
import html
import os
import re
import sys
from html.parser import HTMLParser

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SHEET_DIR = os.path.join(ROOT, "pkgdown", "assets", "cheatsheet")
PAGE = os.path.join(SHEET_DIR, "FastSurvival_cheatsheet.html")
MAX_WIDTH = 78

VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link",
        "meta", "param", "source", "track", "wbr"}
BLOCK = re.compile(r'(?s)<pre><code class="language-r"([^>]*)>(.*?)</code></pre>')
BASE_FUNCTIONS = {"plot", "as.data.frame", "coef", "confint", "set.seed"}
# Columns of the results, objects of the examples and values, by origin
NAMES = {
    "sim", "group", "accrual_time", "tte", "event",        # simdata_fast()
    "logrank.z", "cox.z",                                  # analysis_fast()
    "nominal.p",                                           # gsbound_fast()
    "arm",                                                 # pairwise_fast()
    "Inf",
    "onc", "bnd_fut",                                      # objects
}


def read(*path):
    with open(os.path.join(ROOT, *path), encoding="utf-8") as f:
        return f.read()


class Tags(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.stack = []
        self.problems = []
        self.links = []
        self.images = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "a" and a.get("href"):
            self.links.append(a["href"])
        if tag == "img" and a.get("src"):
            self.images.append(a["src"])
            if not a.get("alt"):
                self.problems.append("l.%d: image without alt text" % self.getpos()[0])
        if tag not in VOID:
            self.stack.append((tag, self.getpos()[0]))

    def handle_startendtag(self, tag, attrs):
        pass

    def handle_endtag(self, tag):
        if tag in VOID:
            return
        if self.stack and self.stack[-1][0] == tag:
            self.stack.pop()
        else:
            opened = self.stack[-1] if self.stack else ("none", 0)
            self.problems.append("l.%d: </%s> closes <%s> of l.%d"
                                 % (self.getpos()[0], tag, opened[0], opened[1]))

    def close(self):
        super().close()
        for tag, line in self.stack:
            self.problems.append("l.%d: <%s> is not closed" % (line, tag))


def package():
    """Exported functions, help pages, vignettes, arguments, values of stat."""
    exported = set(re.findall(r"^export\(([^)]+)\)", read("NAMESPACE"), re.M))
    man = {f[:-3] for f in os.listdir(os.path.join(ROOT, "man")) if f.endswith(".Rd")}
    vignettes = {f[:-4] for f in os.listdir(os.path.join(ROOT, "vignettes"))
                 if f.endswith(".Rmd")}
    arguments = set()
    for topic in man:
        rd = read("man", topic + ".Rd")
        m = re.search(r"(?ms)^\\arguments\{(.*?)^\}", rd)
        if m:
            for item in re.findall(r"\\item\{([^}]+)\}", m.group(1)):
                arguments |= {x.strip() for x in item.split(",")}
    m = re.search(r"(?s)\\item\{stat\}\{(.*?)Defaults to",
                  read("man", "analysis_fast.Rd"))
    stats = set(re.findall(r'"([a-z]+)"', m.group(1)))
    return exported, man, vignettes, arguments, stats


def check(text, pkg):
    exported, man, vignettes, arguments, stats = pkg
    problems = []

    # 1. Tags, characters and line ends
    t = Tags()
    t.feed(text)
    t.close()
    problems += ["tags: " + p for p in t.problems]
    if not text.isascii():
        problems.append("text: characters that are not ASCII")
    if "\r" in text:
        problems.append("text: line ends are not LF")

    # 2. Links of the site
    linked, articles = set(), set()
    for href in t.links:
        m = re.match(r"^\.\./reference/(.+)\.html$", href)
        if m and m.group(1) != "index":
            linked.add(m.group(1))
            if m.group(1) not in man:
                problems.append("link: no help page for " + href)
        m = re.match(r"^\.\./articles/(.+)\.html$", href)
        if m:
            articles.add(m.group(1))
            if m.group(1) not in vignettes:
                problems.append("link: no vignette for " + href)
    for name in sorted(vignettes - articles):
        problems.append("link: the vignette %s is not linked" % name)

    # 3. Functions
    prose = BLOCK.sub("", text)
    codes = [html.unescape(c) for c in re.findall(r"<code>([^<]*)</code>", prose)]
    for c in codes:
        for name in re.findall(r"([A-Za-z_.][A-Za-z0-9_.]*)\(", c):
            if name not in exported | BASE_FUNCTIONS and name != "c":
                problems.append("text: %s() is not an exported function" % name)
    for name in sorted(exported - linked):
        problems.append("link: %s() has no link to its help page" % name)

    # 4. Arguments and columns
    for c in codes:
        m = re.match(r"^([A-Za-z][A-Za-z0-9_.]*)( = .*)?$", c)
        w = re.match(r"^([A-Za-z][A-Za-z0-9_.]*\.)\*$", c)
        if w:
            if not any(a.startswith(w.group(1)) for a in arguments):
                problems.append("text: no argument begins with " + w.group(1))
        elif m and m.group(1) not in arguments | NAMES:
            problems.append("text: %s is not an argument" % m.group(1))

    # 5. Values of stat
    rows = re.findall(r'(?s)<tr><td><a href="\.\./reference/\w+\.html">.*?</tr>',
                      prose.split("</table>")[0])
    named = {html.unescape(x) for row in rows
             for x in re.findall(r'<td><code>"([a-z]+)"</code></td></tr>$', row)}
    if named != stats:
        problems.append("table: values of stat that differ from analysis_fast(): "
                        + ", ".join(sorted(named ^ stats)))

    # 6. Figures
    figures = set()
    for attrs, _ in BLOCK.findall(text):
        figures |= set(re.findall(r'data-figure="([^"]+)"', attrs))
    shown = set()
    for src in t.images:
        m = re.match(r"^figures/([^/]+)\.png$", src)
        if not m:
            problems.append("figure: unexpected image " + src)
        else:
            shown.add(m.group(1))
    fig_dir = os.path.join(SHEET_DIR, "figures")
    files = {f[:-4] for f in os.listdir(fig_dir)} if os.path.isdir(fig_dir) else set()
    for name in sorted(shown ^ figures):
        problems.append("figure: %s has no image or no code block" % name)
    for name in sorted(figures ^ files):
        problems.append("figure: %s has no PNG file or no code block" % name)

    # 7. Width of the code
    for i, (_, code) in enumerate(BLOCK.findall(text), start=1):
        for line in html.unescape(code).splitlines():
            if len(line) > MAX_WIDTH:
                problems.append("code: block %d has a line of %d characters"
                                % (i, len(line)))
    return problems


def main():
    pkg = package()
    with open(PAGE, encoding="utf-8", newline="") as f:
        text = f.read()
    problems = check(text, pkg)
    if "--self-check" in sys.argv:
        plants = {
            "unbalanced tags": ("</main>", "<div><p>x</p>\n</main>"),
            "character that is not ASCII": ("cheat sheet</h1>", "cheat sheet\u2014</h1>"),
            "missing help page": ('href="../reference/size_fast.html"', 'href="../reference/size_fst.html"'),
            "missing vignette": ('href="../articles/validation.html"', 'href="../articles/validate.html"'),
            "unknown function": ("<code>coef()</code>", "<code>coefs()</code>"),
            "unknown argument": ("<code>min.gap</code>", "<code>min.gaps</code>"),
            "unknown family of arguments": ("<code>h1s.*</code>", "<code>h3s.*</code>"),
            "wrong value of stat": ('<td><code>"ahr"</code></td></tr>', '<td><code>"ahrs"</code></td></tr>'),
            "figure without a block": ('data-figure="bounds"', 'data-figure="bound"'),
            "long line of code": ("head(res)", "head(res)" + " " * MAX_WIDTH + "# x"),
        }
        ok = not problems
        print("%s  the unmodified page has %d problem(s)"
              % ("PASS" if ok else "FAIL", len(problems)))
        for name, (old, new) in plants.items():
            planted = text.replace(old, new, 1)
            found = planted != text and len(check(planted, pkg)) > len(problems)
            ok &= found
            print("%s  planted %s is %s" % ("PASS" if found else "FAIL", name,
                                            "reported" if found else "NOT reported"))
        print("self-check: " + ("PASS" if ok else "FAIL"))
        sys.exit(0 if ok else 1)
    blocks = BLOCK.findall(text)
    print("Page: " + os.path.relpath(PAGE, ROOT).replace(os.sep, "/"))
    for p in problems:
        print("FAIL  " + p)
    print("INFO  %d code blocks, %d exported functions, %d vignettes"
          % (len(blocks), len(pkg[0]), len(pkg[2])))
    print("Result: %s (%d problem(s))" % ("PASS" if not problems else "FAIL", len(problems)))
    sys.exit(0 if not problems else 1)


if __name__ == "__main__":
    main()
