"""Static checks for the documentation site under docs/.

Run from the repository root with `python3 scripts/check_site.py`. It verifies
the five-piece structure, per-page chrome, report-style layout rules, API
completeness against the generated interfaces, the compiled demo wiring and
that the CSS keeps standard scrollbar properties inside the feature query.
Exit code is non-zero when any check fails."""

import html.parser
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
PAGES = ["index.html", "guide.html", "api.html", "workbench.html"]
REQUIRED_ASSETS = ["assets/logo.svg", "assets/site.css", "assets/site.js"]
PKG_DIRS = [
    "src", "src/spec", "src/form", "src/presolve", "src/detect", "src/cone",
    "src/kkt", "src/verify", "src/simplex", "src/ipm", "src/pdhg",
    "src/drivers/wgpu", "src/admm", "src/qp", "src/sdp", "src/search",
    "src/mip", "src/nlp", "src/cp", "src/minlp", "src/stoch", "src/diff",
    "src/bo", "src/evo", "src/swarm", "src/local", "src/dfo", "src/io",
    "src/tune", "src/auto", "src/laws",
]

errors = []


def fail(msg):
    errors.append(msg)


class Page(html.parser.HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tags = []
        self.ids = set()
        self.links = []
        self.scripts = []
        self.styles = []
        self.meta = []
        self.img_alt = []
        self.pres_lang = []
        self.zh_attrs = 0
        self.html_attrs = None
        self.script_srcs = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        self.tags.append(tag)
        if "id" in a:
            self.ids.add(a["id"])
        if tag == "html":
            self.html_attrs = a
        if tag == "a" and "href" in a:
            self.links.append(a["href"])
        if tag == "script" and "src" in a:
            self.scripts.append(a["src"])
        if tag == "link" and a.get("rel"):
            if "stylesheet" in a["rel"]:
                self.styles.append(a.get("href", ""))
            elif a["rel"] == "icon":
                self.meta.append(("icon", a.get("href", "")))
        if tag == "meta" and a.get("name"):
            self.meta.append((a["name"], a.get("content", "")))
        if tag == "img":
            self.img_alt.append("alt" in a and bool(a["alt"].strip()))
        if tag == "pre" and "data-lang" in a:
            self.pres_lang.append(a["data-lang"])
        if any(k.startswith("data-zh") for k in a):
            self.zh_attrs += 1


def internal_target(href):
    if href.startswith(("#", "http://", "https://", "mailto:", "data:")):
        return None
    return href.split("#", 1)[0].split("?", 1)[0]


for name in PAGES:
    path = DOCS / name
    if not path.exists():
        fail(f"missing page docs/{name}")
        continue
    text = path.read_text(encoding="utf-8")
    p = Page()
    p.feed(text)
    if p.html_attrs is None or p.html_attrs.get("lang") != "en":
        fail(f'{name}: <html lang="en"> is required (Chinese is layered on top)')
    if "viewport" not in [m[0] for m in p.meta]:
        fail(f"{name}: viewport meta is missing")
    icon = [v for k, v in p.meta if k == "icon"]
    if not icon:
        fail(f"{name}: favicon link is missing")
    elif not (icon[0].startswith("data:image/svg+xml,") and "xmlns='" in icon[0] and "'" in icon[0]):
        fail(f"{name}: favicon data URI must carry xmlns and single-quoted attributes")
    if "assets/site.css" not in p.styles:
        fail(f"{name}: does not load assets/site.css")
    if text.count("assets/logo.svg") < 2:
        fail(f"{name}: logo.svg should appear in the header and footer/body")
    if p.zh_attrs < 12:
        fail(f"{name}: expected bilingual data-zh labels ({p.zh_attrs} found)")
    if "data-theme-option" not in text or "data-lang-option" not in text:
        fail(f"{name}: edition controls (theme / language) are missing")
    if "assets/site.js" not in p.scripts:
        fail(f"{name}: assets/site.js is not loaded")
    for src in p.scripts:
        if src.startswith("http"):
            fail(f"{name}: external script {src}")
    for href in p.links:
        if href.startswith("http://"):
            fail(f"{name}: insecure link {href}")
        target = internal_target(href)
        if target and not (DOCS / target).exists():
            fail(f"{name}: broken local link {href}")
    for href in p.styles:
        if href.startswith("http") and not href.startswith("https://fonts.googleapis.com"):
            fail(f"{name}: unexpected external stylesheet {href}")
    gh = sum(1 for h in p.links if "github.com/moonbitstack/moonopt" in h)
    if gh < 2:
        fail(f"{name}: needs GitHub links in both header and footer ({gh} found)")
    for link in ("index.html", "guide.html", "api.html", "workbench.html"):
        if link not in " ".join(p.links):
            fail(f"{name}: missing navigation link to {link}")
    if not all(p.img_alt):
        fail(f"{name}: an <img> is missing alt text")
    if re.search(r"\b0\.\d+\.\d+\b", text):
        fail(f"{name}: hard-codes a module version number")
    if name in ("index.html", "guide.html"):
        if '<pre data-lang="mbt"' not in text:
            fail(f"{name}: expected at least one compile-checked MoonBit block")
    if name == "workbench.html":
        if "engine/moonopt.js" not in text or "moonopt_run" not in text:
            fail("workbench.html: must load the compiled engine and call moonopt_run")
        if 'id="wbChart"' not in text:
            fail("workbench.html: convergence chart is missing")
        if "verify_solution" not in text:
            fail("workbench.html: verification panel is missing")
    if name == "index.html":
        if "Operations Review" not in text or 'id="decision"' not in text:
            fail("index.html: report structure is missing")
        if 'data-sc="fuel"' not in text or 'id="netOpt"' not in text:
            fail("index.html: report interactions are missing")

for rel in REQUIRED_ASSETS:
    if not (DOCS / rel).exists():
        fail(f"missing docs/{rel}")

# API completeness against every interface file.
api_text = (DOCS / "api.html").read_text(encoding="utf-8") if (DOCS / "api.html").exists() else ""
if api_text:
    entry_count = len(re.findall(r'class="api-entry"', api_text))
    expected = 0
    for folder in PKG_DIRS:
        mbti = ROOT / folder / "pkg.generated.mbti"
        if not mbti.exists():
            fail(f"missing interface file {folder}/pkg.generated.mbti")
            continue
        for line in mbti.read_text(encoding="utf-8").splitlines():
            m = re.match(
                r"pub(?:\(all\)|\(open\))?\s+(?:fn(?:\[[^\]]*\])?|let|struct|enum|suberror|trait|type|typealias)\s+([A-Za-z_]\w*(?:::[A-Za-z_]\w*)?)",
                line,
            )
            if m:
                expected += 1
                leaf = m.group(1).split("::")[-1]
                if f">{leaf}<" not in api_text and f">{m.group(1)}<" not in api_text:
                    fail(f"api.html: missing item {folder}/{m.group(1)}")
    if entry_count < expected:
        fail(f"api.html: has {entry_count} entries but interfaces declare {expected} public names")
    if "scripts/gen_api.py" not in api_text:
        fail("api.html: does not state its generator")

# CSS rules.
css_path = DOCS / "assets/site.css"
css = css_path.read_text(encoding="utf-8") if css_path.exists() else ""
if css:
    if "user-select: none" not in css or "-webkit-user-select: none" not in css:
        fail("site.css: global user-select: none is missing")
    if "no-contextual" not in css:
        fail("site.css: font-variant-ligatures: no-contextual is missing")
    if "prefers-reduced-motion" not in css:
        fail("site.css: reduced-motion handling is missing")
    if "::-webkit-scrollbar" not in css:
        fail("site.css: custom scrollbars are missing")
    marker = "@supports not selector(::-webkit-scrollbar)"
    stripped, pos = [], 0
    while True:
        i = css.find(marker, pos)
        if i < 0:
            stripped.append(css[pos:])
            break
        stripped.append(css[pos:i])
        j = css.find("{", i)
        depth, k = 1, j + 1
        while k < len(css) and depth > 0:
            if css[k] == "{":
                depth += 1
            elif css[k] == "}":
                depth -= 1
            k += 1
        stripped.append(" ")
        pos = k
    outside = "".join(stripped)
    if re.search(r"scrollbar-(width|color)\s*:", outside):
        fail("site.css: scrollbar-width/color must stay inside @supports not selector(::-webkit-scrollbar)")
    for block in re.finditer(r"([^{}]+)\{([^{}]*)\}", css):
        sel, body = block.group(1).strip().split("\n")[-1], block.group(2)
        if "border-radius" in body and re.search(r"border-(left|right|top|bottom)\s*:", body):
            fail(f"site.css: one-sided border with border-radius in '{sel.strip()}'")

# Index inline CSS uses the same scrollbar guard and no sided-radius combination.
index_text = (DOCS / "index.html").read_text(encoding="utf-8") if (DOCS / "index.html").exists() else ""
m = re.search(r"<style>(.*?)</style>", index_text, re.S)
if m:
    inline = m.group(1)
    marker = "@supports not selector(::-webkit-scrollbar)"
    i = inline.find(marker)
    if i >= 0:
        j = inline.find("{", i); depth, k = 1, j + 1
        while k < len(inline) and depth > 0:
            if inline[k] == "{": depth += 1
            elif inline[k] == "}": depth -= 1
            k += 1
        out = inline[:i] + " " + inline[k:]
    else:
        out = inline
    if re.search(r"scrollbar-(width|color)\s*:", out):
        fail("index.html: scrollbar-width/color must stay inside @supports not selector(::-webkit-scrollbar)")
    for block in re.finditer(r"([^{}]+)\{([^{}]*)\}", inline):
        sel, body = block.group(1).strip().split("\n")[-1], block.group(2)
        if "border-radius" in body and re.search(r"border-(left|right|top|bottom)\s*:", body):
            fail(f"index.html: one-sided border with border-radius in '{sel.strip()}'")

# Browser glue and ignore rules.
glue = ROOT / "src/examples/browser"
if not (glue / "moon.pkg").exists() or not (glue / "demo.mbt").exists():
    fail("browser glue package is missing")
else:
    if 'pkgtype(kind: "foreign_library")' not in (glue / "moon.pkg").read_text(encoding="utf-8"):
        fail("browser glue must be a foreign_library package")
    if '#export_name("moonopt_run")' not in (glue / "demo.mbt").read_text(encoding="utf-8"):
        fail("browser glue must export moonopt_run")
if "src/examples/" not in (ROOT / ".moonignore").read_text(encoding="utf-8"):
    fail(".moonignore must exclude src/examples/")
if "docs/engine/" not in (ROOT / ".gitignore").read_text(encoding="utf-8"):
    fail(".gitignore must exclude docs/engine/")
logo = DOCS / "assets" / "logo.svg"
if logo.exists():
    svg = logo.read_text(encoding="utf-8")
    if "<svg" not in svg or "viewBox=" not in svg or 'xmlns="http://www.w3.org/2000/svg"' not in svg:
        fail("logo.svg: needs a viewBox and xmlns")
if not (DOCS / "skills" / "moonopt" / "SKILL.md").exists():
    fail("docs/skills/moonopt/SKILL.md is missing")
if not (ROOT / ".github" / "workflows" / "docs.yml").exists():
    fail(".github/workflows/docs.yml is missing")

if errors:
    print("site check failed:")
    for e in errors:
        print(" -", e)
    sys.exit(1)
print("site check passed: 4 pages, shared assets, report chrome, API complete, CSS rules honoured")
