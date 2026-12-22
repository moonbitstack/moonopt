"""Regenerate docs/api.html from every package's pkg.generated.mbti and the
`///` doc comments in its sources. Run from the repository root with
`python3 scripts/gen_api.py`. Output is deterministic; CI reruns the script and
requires an empty diff."""

import html
import pathlib
import re
import sys
import urllib.parse

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"

PACKAGES = [
    ("moonopt", "src", "moonbitstack/moonopt", "Root facade and turnkey entry points: solve a model and verify a returned point against the original model."),
    ("spec", "src/spec", "moonbitstack/moonopt/spec", "The contract: variables, linear and quadratic terms, constraints, model container, options, result record, termination status, and Ask-Tell search spaces."),
    ("form", "src/form", "moonbitstack/moonopt/form", "DCP symbolic convexity checks, Rockafellar-Uryasev CVaR, interval bound propagation, and shared ReLU/tree MILP encoders."),
    ("presolve", "src/presolve", "moonbitstack/moonopt/presolve", "LP presolve/postsolve variable elimination and Ruiz infinity-norm equilibration scaling."),
    ("detect", "src/detect", "moonbitstack/moonopt/detect", "Structural fingerprinting that classifies a model as LP, MILP, QP or MIQP before routing."),
    ("cone", "src/cone", "moonbitstack/moonopt/cone", "Open Cone trait with Zero, NonNeg, SOC, RotatedSOC, Exp, Power, and PSD cones plus Jacobi eigendecomposition."),
    ("kkt", "src/kkt", "moonbitstack/moonopt/kkt", "KKT residual checks and SPD, SQD, SID, BBD, and DD128 iterative-refinement linear solvers."),
    ("verify", "src/verify", "moonbitstack/moonopt/verify", "Independent substitution (F64 and DD128), deletion-filter IIS conflict detection, and minimum-L1 feasibility relaxation."),
    ("simplex", "src/simplex", "moonbitstack/moonopt/simplex", "Revised two-phase simplex solver for linear programs with equality, inequality and ranged bounds."),
    ("ipm", "src/ipm", "moonbitstack/moonopt/ipm", "Primal-dual interior-point solver (Mehrotra/Gondzio/Newton) for LP and convex QP."),
    ("pdhg", "src/pdhg", "moonbitstack/moonopt/pdhg", "First-order Chambolle-Pock and restarted Halpern primal-dual hybrid gradient solvers for box-constrained linear programs."),
    ("drivers/wgpu", "src/drivers/wgpu", "moonbitstack/moonopt/drivers/wgpu", "Isolated optional WebGPU five-stage PDHG driver built on moontile kernels."),
    ("admm", "src/admm", "moonbitstack/moonopt/admm", "OSQP-style ADMM operator-splitting convex QP solver with adaptive rho and sparse KKT reuse."),
    ("qp", "src/qp", "moonbitstack/moonopt/qp", "Proximal augmented-Lagrangian and DAQP dual active-set dense QP solvers for repeated MPC solves."),
    ("sdp", "src/sdp", "moonbitstack/moonopt/sdp", "Semidefinite programming solvers: ADMM PSD projection, Burer-Monteiro low-rank, primal-dual HKM/NT, and dual-scaling IPM."),
    ("search", "src/search", "moonbitstack/moonopt/search", "Rollbackable integer-interval trail and lazy clause generation propagator bridging moonsmt/sat."),
    ("mip", "src/mip", "moonbitstack/moonopt/mip", "Branch-and-bound MILP, five cut families, heuristics, solution pool, Benders and Dantzig-Wolfe decomposition, and outer-approximation MINLP."),
    ("nlp", "src/nlp", "moonbitstack/moonopt/nlp", "BFGS, L-BFGS-B, Augmented Lagrangian, filter line-search IPM with watchdog/restoration, sparse SQP, Levenberg-Marquardt, and symbolic autodiff."),
    ("cp", "src/cp", "moonbitstack/moonopt/cp", "SMT-backed integer-linear feasibility, LCG bridge, LNS, and global AllDifferent, NoOverlap, Cumulative, Circuit, Element, and Table constraints."),
    ("minlp", "src/minlp", "moonbitstack/moonopt/minlp", "Deterministic global nonconvex bilinear MINLP via McCormick convex envelopes and interval-guided spatial branch-and-bound."),
    ("stoch", "src/stoch", "moonbitstack/moonopt/stoch", "Two-stage stochastic LP solvers: extensive form and L-shaped Benders decomposition."),
    ("diff", "src/diff", "moonbitstack/moonopt/diff", "Implicit KKT forward (JVP) and adjoint (VJP) sensitivity differentiation for convex QP layers."),
    ("bo", "src/bo", "moonbitstack/moonopt/bo", "GP kernel algebra, ExactGp Cholesky surrogate, GP-EI, ConstrainedEI, qEHVI, TPE, MOTPE, ParEGO, RGPE, CFO, ASHA, and fANOVA."),
    ("evo", "src/evo", "moonbitstack/moonopt/evo", "Separable and full-covariance CMA-ES (IPOP), Differential Evolution, Pareto dominance, NSGA-II, and reference-point NSGA-III."),
    ("swarm", "src/swarm", "moonbitstack/moonopt/swarm", "Swarm intelligence optimizers: PSO (batch and Ask-Tell), Ant Colony, Artificial Bee Colony, and Grey Wolf."),
    ("local", "src/local", "moonbitstack/moonopt/local", "Local and metaheuristic search: simulated annealing (batch and Ask-Tell), Tabu Search, and Variable Neighborhood Search."),
    ("dfo", "src/dfo", "moonbitstack/moonopt/dfo", "Derivative-free Nelder-Mead, Powell, COBYLA, BOBYQA, and Jones DIRECT black-box minimizers."),
    ("io", "src/io", "moonbitstack/moonopt/io", "LP, MPS/QPS, gzipped MPS (.mps.gz), CBF, SDPA, FlatZinc, `.sol`, `.bas`, and `.prm` interchange formats."),
    ("tune", "src/tune", "moonbitstack/moonopt/tune", "Open Selector trait and rule-based structural fingerprint solver router."),
    ("auto", "src/auto", "moonbitstack/moonopt/auto", "Structure-aware deterministic portfolio runner with presolve, routing, and DD128/exact verification escalation."),
    ("laws", "src/laws", "moonbitstack/moonopt/laws", "Formal invariant obligations checked with `moon prove`."),
]

DECL = re.compile(r"^pub(?:\((?:all|open)\))?\s+(fn(?:\[[^\]]*\])?|let|struct|enum|suberror|trait|typealias|type)\s+([A-Za-z_]\w*(?:::[A-Za-z_]\w*)?)")
VAR = re.compile(r"^\s+([A-Z]\w*)\s*(?:\([^)]*\))?\s*(?://\s*(.*))?$")


def favicon_uri():
    logo = (DOCS / "assets" / "logo.svg").read_text(encoding="utf-8")
    m = re.search(r"<defs>(.*?)</defs>", logo, re.S)
    defs = m.group(1).strip() if m else ""
    paths = "".join(re.findall(r"<path[^>]*/>", logo))
    svg = (
        "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 1024 1024'><defs>"
        + defs.replace('"', "'")
        + "<style>@media (prefers-color-scheme:dark){path{fill:#fff}}</style></defs>"
        + paths.replace('"', "'")
        + "</svg>"
    )
    svg = re.sub(r"\n\s*", "", svg)
    return "data:image/svg+xml," + urllib.parse.quote(svg, safe="'=:/")


def sources(folder):
    for path in sorted((ROOT / folder).glob("*.mbt")):
        if path.name.endswith(("_test.mbt", "_wbtest.mbt")):
            continue
        yield path.read_text(encoding="utf-8").splitlines()


def docs_of(folder):
    out = {}
    for lines in sources(folder):
        pending, owner = [], None
        for line in lines:
            stripped = line.strip()
            if stripped == "///|":
                pending = []
                continue
            if stripped.startswith("///"):
                pending.append(stripped[3:].strip())
                continue
            if stripped.startswith("#"):
                continue
            m = DECL.match(line)
            if m:
                if pending:
                    out[m.group(2)] = "\n".join(pending)
                owner = m.group(2) if m.group(1) == "enum" else None
                pending = []
                continue
            if owner:
                if line.startswith("}"):
                    owner = None
                else:
                    v = VAR.match(line)
                    if v and v.group(2):
                        out[owner + "." + v.group(1)] = v.group(2)
            pending = []
    return out


def items_of(folder):
    lines = (ROOT / folder / "pkg.generated.mbti").read_text(encoding="utf-8").splitlines()
    items, block, derives = [], None, []
    for line in lines:
        m = re.match(r"#derive\((.*)\)$", line)
        if m:
            derives = [part.strip().split(".")[-1] for part in m.group(1).split(",")]
            continue
        if block is not None:
            if line.startswith("}"):
                items.append(block)
                block = None
            elif line.strip():
                block["body"].append(line.strip())
            continue
        if not line.startswith("pub"):
            continue
        m = re.match(r"pub(?:\((?:all|open)\))?\s+(enum|struct|suberror|trait)\s+(\w+)", line)
        if m:
            block = {
                "kind": m.group(1),
                "name": m.group(2),
                "sig": line.rstrip(" {").strip(),
                "body": [],
                "derives": derives,
            }
            derives = []
            if not line.rstrip().endswith("{"):
                items.append(block)
                block = None
            continue
        m = re.match(r"pub fn (\w+)::(\w+)", line)
        if m:
            items.append({"kind": "method", "name": m.group(1) + "::" + m.group(2), "sig": line.strip(), "owner": m.group(1)})
            continue
        m = re.match(r"pub fn (\w+)", line)
        if m:
            items.append({"kind": "fn", "name": m.group(1), "sig": line.strip()})
            continue
        m = re.match(r"pub let (\w+)", line)
        if m:
            items.append({"kind": "let", "name": m.group(1), "sig": line.strip()})
            continue
        m = re.match(r"pub (typealias|type) (\w+)", line)
        if m:
            items.append({"kind": m.group(1), "name": m.group(2), "sig": line.strip()})
            continue
        m = re.match(r"pub impl (\w+(?:\[[^\]]*\])?) for (\w+)", line)
        if m:
            items.append({"kind": "impl", "name": m.group(1), "sig": line.strip(), "owner": m.group(2)})
        derives = []
    return items


FENCE = re.compile(r"```[^\n`]*\n(.*?)```", re.S)


def inline(text):
    if not text:
        return ""
    text = html.escape(text, quote=False)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    return f"<p>{text}</p>"


def prose(text):
    if not text:
        return ""
    out, pos = [], 0
    for m in FENCE.finditer(text):
        out.append(inline(text[pos:m.start()].strip()))
        code = html.escape(m.group(1).strip("\n"), quote=False)
        out.append(f'<pre class="code-inline">{code}</pre>')
        pos = m.end()
    out.append(inline(text[pos:].strip()))
    return "".join(part for part in out if part)


def sig(text):
    return f'<pre class="sig">{html.escape(text.strip(), quote=False)}</pre>'


def anchor(pkg, name):
    return f"{pkg}-{name}".replace("::", "-").lower()


def render():
    toc, body, total = [], [], 0
    for pkg, folder, route, intro in PACKAGES:
        docs, items = docs_of(folder), items_of(folder)
        types = sorted([i for i in items if i["kind"] in ("struct", "enum", "suberror", "trait")], key=lambda i: i["name"].lower())
        fns = sorted([i for i in items if i["kind"] == "fn"], key=lambda i: i["name"].lower())
        lets = sorted([i for i in items if i["kind"] == "let"], key=lambda i: i["name"].lower())
        aliases = sorted([i for i in items if i["kind"] in ("type", "typealias")], key=lambda i: i["name"].lower())
        methods, impls = {}, {}
        for i in items:
            if i["kind"] == "method":
                methods.setdefault(i["owner"], []).append(i)
            if i["kind"] == "impl":
                impls.setdefault(i["owner"], []).append(i["name"])

        toc.append(f'<a class="pkg" href="#{anchor(pkg, "top")}">{pkg}</a>')
        for f in fns:
            toc.append(f'<a class="sub" href="#{anchor(pkg, f["name"])}">{f["name"]}</a>')
        for t in types:
            toc.append(f'<a class="sub" href="#{anchor(pkg, t["name"])}">{t["name"]}</a>')
        for l in lets:
            toc.append(f'<a class="sub" href="#{anchor(pkg, l["name"])}">{l["name"]}</a>')

        body.append(f'<section class="api-pkg" id="{anchor(pkg, "top")}">')
        body.append(f'<div class="api-band"><h2>{pkg}</h2><span class="route">{route}</span></div>')
        body.append(f'<p class="api-intro">{html.escape(intro)}</p>')

        for f in fns:
            total += 1
            body.append(f'<div class="api-entry" data-name="{pkg} {f["name"]}" id="{anchor(pkg, f["name"])}">')
            body.append(f'<h3><span class="kind">fn</span>{html.escape(f["name"])}</h3>')
            body.append(sig(f["sig"]))
            body.append(f'<div class="doc">{prose(docs.get(f["name"], ""))}</div>')
            body.append("</div>")

        for l in lets:
            total += 1
            body.append(f'<div class="api-entry" data-name="{pkg} {l["name"]}" id="{anchor(pkg, l["name"])}">')
            body.append(f'<h3><span class="kind">let</span>{html.escape(l["name"])}</h3>')
            body.append(sig(l["sig"]))
            body.append(f'<div class="doc">{prose(docs.get(l["name"], ""))}</div>')
            body.append("</div>")

        for a in aliases:
            total += 1
            body.append(f'<div class="api-entry" data-name="{pkg} {a["name"]}" id="{anchor(pkg, a["name"])}">')
            body.append(f'<h3><span class="kind">type</span>{html.escape(a["name"])}</h3>')
            body.append(sig(a["sig"]))
            body.append(f'<div class="doc">{prose(docs.get(a["name"], ""))}</div>')
            body.append("</div>")

        for t in types:
            total += 1
            body.append(f'<div class="api-entry" data-name="{pkg} {t["name"]}" id="{anchor(pkg, t["name"])}">')
            body.append(f'<h3><span class="kind {t["kind"]}">{t["kind"]}</span>{html.escape(t["name"])}</h3>')
            doc = prose(docs.get(t["name"], ""))
            if doc:
                body.append(f'<div class="doc">{doc}</div>')
            body.append(sig(t["sig"] + (" {" if t["body"] else "")))
            if t["body"]:
                rows = []
                for raw in t["body"]:
                    if t["kind"] == "enum":
                        variant = re.match(r"([A-Z]\w*)", raw)
                        note = docs.get(t["name"] + "." + variant.group(1), "") if variant else ""
                    else:
                        field = re.match(r"(\w+)\s*:", raw)
                        note = docs.get(t["name"] + "." + field.group(1), "") if field else ""
                    rows.append(f"<li>{html.escape(raw)}" + (f"<small>{html.escape(note)}</small>" if note else "") + "</li>")
                body.append(f'<ul class="variants">{"".join(rows)}</ul>')
            extra = []
            if impls.get(t["name"]):
                extra.append("implements " + ", ".join(f"<code>{html.escape(n)}</code>" for n in impls[t["name"]]))
            if t.get("derives"):
                extra.append("derives " + ", ".join(f"<code>{html.escape(n)}</code>" for n in t["derives"]))
            if extra:
                body.append(f'<div class="doc"><p>This type {", and ".join(extra)}.</p></div>')
            ms = sorted(methods.get(t["name"], []), key=lambda i: i["name"].lower())
            for m in ms:
                total += 1
                leaf = m["name"].split("::")[-1]
                body.append(f'<div class="api-entry" data-name="{pkg} {html.escape(m["name"])}" id="{anchor(pkg, m["name"])}">')
                body.append(f'<h3><span class="kind">method</span>{html.escape(m["name"])}</h3>')
                body.append(sig(m["sig"]))
                body.append(f'<div class="doc">{prose(docs.get(m["name"], ""))}</div>')
                body.append("</div>")
        body.append("</section>")

    fav = favicon_uri()
    page = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>moonopt — API reference</title>
<meta name="description" content="Complete public interface reference for the moonopt MoonBit mathematical optimisation suite, generated from package interfaces.">
<link rel="icon" href="{fav}">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Instrument+Sans:ital,wght@0,400;0,500;0,600;0,700;1,400&family=JetBrains+Mono:wght@400;500;600&family=Newsreader:ital,opsz,wght@0,6..72,400;0,6..72,500;1,6..72,400;1,6..72,500&display=swap" rel="stylesheet">
<link rel="stylesheet" href="assets/site.css">
</head>
<body>
<header class="doc-mast">
  <div class="mast-in">
    <a class="mast-brand" href="index.html"><img src="assets/logo.svg" alt="moonopt logo"><span><span class="wm">moonopt</span><small>Reference index</small></span></a>
    <nav class="mast-nav" aria-label="Primary">
      <a class="home-link" href="index.html" data-zh="主页">Home</a>
      <a href="guide.html" data-zh="指南">Guide</a>
      <a class="on" href="api.html" data-zh="参考">Reference</a>
      <a href="workbench.html" data-zh="工作台">Workbench</a>
      <a class="gh" href="https://github.com/moonbitstack/moonopt"><svg viewBox="0 0 16 16" fill="currentColor" aria-hidden="true"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.01 8.01 0 0 0 16 8c0-4.42-3.58-8-8-8Z"/></svg><span>GitHub</span></a>
    </nav>
    <details class="edition">
      <summary aria-label="Edition settings"><i></i><span data-zh="版式">Edition</span><span data-edition-state>system</span></summary>
      <div class="edition-panel">
        <fieldset>
          <legend data-zh="主题">Theme</legend>
          <div class="edition-opts">
            <label><input type="radio" name="theme" value="system" data-theme-option checked><span data-zh="自动">System</span></label>
            <label><input type="radio" name="theme" value="light" data-theme-option><span data-zh="浅色">Light</span></label>
            <label><input type="radio" name="theme" value="dark" data-theme-option><span data-zh="深色">Dark</span></label>
            <label><input type="radio" name="theme" value="scheduled" data-theme-option><span data-zh="07–19 日间">Scheduled</span></label>
          </div>
          <div class="edition-zone">
            <label for="edition-tz" data-zh="时区">Zone</label>
            <input id="edition-tz" data-zone-input list="tz-list" placeholder="Asia/Shanghai" autocomplete="off" spellcheck="false">
            <datalist id="tz-list"><option value="UTC"></option><option value="Asia/Shanghai"></option><option value="Asia/Tokyo"></option><option value="Asia/Singapore"></option><option value="Europe/London"></option><option value="America/New_York"></option><option value="America/Los_Angeles"></option></datalist>
          </div>
          <p class="edition-note" data-zh="手动切换仅存于本次会话。定时模式按 07:00–19:00 视为日间。">Manual choices live in this session only. Scheduled treats 07:00–19:00 as day.</p>
        </fieldset>
        <fieldset>
          <legend data-zh="语言">Language</legend>
          <div class="edition-opts">
            <label><input type="radio" name="lang" value="en" data-lang-option checked><span>English</span></label>
            <label><input type="radio" name="lang" value="zh" data-lang-option><span>中文</span></label>
          </div>
        </fieldset>
      </div>
    </details>
  </div>
</header>

<main class="doc-wrap">
  <section class="doc-hero">
    <div>
      <div class="doc-kicker" data-zh="参考档案 · 生成自接口">Reference folio · generated from interfaces</div>
      <h1 data-zh="每一个公开条目，逐项列出。">Every public entry, <em>listed once</em>.</h1>
      <p class="lead" data-zh="本页由 scripts/gen_api.py 从各包的 pkg.generated.mbti 与源码中的文档注释确定性生成；CI 重跑后要求零差异。">This page is generated deterministically by <code>scripts/gen_api.py</code> from every package's <code>pkg.generated.mbti</code> and the <code>///</code> doc comments in source; CI reruns it and requires an empty diff.</p>
      <div class="doc-meta">
        <div><span data-zh="包">Packages</span><b>{len(PACKAGES)}</b></div>
        <div><span data-zh="公开条目">Public entries</span><b>{total}</b></div>
        <div><span data-zh="数据来源">Source</span><b>pkg.generated.mbti</b></div>
      </div>
    </div>
  </section>

  <div class="api-tools">
    <div class="api-search">
      <label for="api-filter" data-zh="检索">Filter</label>
      <input id="api-filter" type="search" placeholder="type a name, package or keyword…" aria-label="Filter API entries">
    </div>
    <span class="api-count" id="api-count">{total} / {total} entries</span>
  </div>

  <div class="api-layout">
    <aside class="api-toc" aria-label="Contents">
      <div class="toc-title">Packages</div>
      {"".join(toc)}
    </aside>
    <div>
      {chr(10).join(body)}
      <p class="api-empty" data-zh="没有匹配的条目。">No entries match that filter.</p>
    </div>
  </div>
</main>
<footer class="doc-footer">
  <div class="doc-wrap df-in">
    <span class="df-brand"><img src="assets/logo.svg" alt="moonopt"> <b>moonopt</b> · API reference</span>
    <span>Generated from package interfaces · <a href="https://github.com/moonbitstack/moonopt">GitHub ↗</a></span>
    <span><a href="index.html">Home</a> · <a href="guide.html">Guide</a> · <a href="workbench.html">Workbench</a> · <a href="https://mooncakes.io/docs/moonbitstack/moonopt">mooncakes</a></span>
  </div>
</footer>
<script src="assets/site.js"></script>
</body>
</html>
'''
    return page


def main():
    out = render()
    path = DOCS / "api.html"
    path.write_text(out, encoding="utf-8", newline="\n")
    print(f"wrote docs/api.html ({len(PACKAGES)} packages)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
