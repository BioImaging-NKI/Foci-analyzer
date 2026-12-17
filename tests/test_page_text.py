"""Rules for the text in the page (static/): one way of giving help, and no browser boxes.

An explanation goes behind a [?] (class "help", helpIcon in util.js): it stays open, can be read at leisure and
works without a mouse. A hover text (title) is only a short hint: what a button does, its key, a value that is cut
off. So a fixed hover text is at most one line.
"""

import re
from pathlib import Path

STATIC = Path(__file__).resolve().parents[1] / "src" / "foci_analyzer" / "static"
LONGEST = 125  # characters: one line of a hover text


def fixed_titles():
    """(file, text) of every hover text written out in the page or its scripts (not those made from values)."""
    html = (STATIC / "app.html").read_text(encoding="utf-8")
    for t in re.findall(r'title="([^"]*)"', html):
        yield "app.html", t
    for name in ("app.js", "results.js", "results-window.js", "viewer.js", "util.js", "table.js"):
        js = (STATIC / name).read_text(encoding="utf-8")
        for t in re.findall(r'title: "((?:[^"\\]|\\.)*)"', js):
            yield name, t
        for t in re.findall(r"title: `([^`]*)`", js):
            yield name, re.sub(r"\$\{[^}]*\}", "…", t)


def test_hover_texts_are_short():
    long = [(f, len(t), t[:80]) for f, t in fixed_titles() if len(t) > LONGEST]
    assert not long, f"put these explanations behind a [?] (helpIcon) and keep a short hover text: {long}"


def test_no_browser_boxes():
    for name in ("app.js", "results.js", "viewer.js", "table.js"):
        js = (STATIC / name).read_text(encoding="utf-8")
        assert not re.search(r"(?<![\w.])(alert|confirm|prompt)\(", js), f"{name}: use ask, choose or askText (util.js)"


def test_the_scripts_only_use_elements_that_exist():
    """$("name") of an element that was taken out of the page stops the function it is in."""
    text = {p.name: p.read_text(encoding="utf-8") for p in STATIC.iterdir() if p.suffix in (".js", ".html")}
    made = {i for t in text.values() for i in re.findall(r"""\bid(?:=|\s*[:=]\s*)["'`]([\w-]+)""", t)}
    used = {(name, i) for name, t in text.items() for i in re.findall(r'\$\("([\w-]+)"\)', t)}
    assert used and not {u for u in used if u[1] not in made}
