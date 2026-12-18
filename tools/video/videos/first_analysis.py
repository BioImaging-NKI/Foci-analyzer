"""Your first analysis (manual/start/first-analysis.md): what the window does while first_analysis.txt is said.

v.say(id) starts a line (after the previous one); the actions after it happen while it is said. Waits for the
program (the analysis) are cut out of the video by v.wait_for.
"""

THUMBS_READY = ("document.querySelectorAll('#thumbs .pic').length === 2 && "
                "!document.querySelector('#thumbs .pic.loading')")
PREVIEW_READY = ("window.FA && window.FA.V.preview && "
                 "/^(Ready|From the analysis)/.test(document.getElementById('status').textContent)")
RESULTS_OPEN = ("document.querySelector('#page-results') && !document.querySelector('#page-results').hidden && "
                "document.querySelectorAll('.card.gp').length > 0")


def prepare(v, call):
    """The settings of the example (manual: step 3) are in the window before the film starts."""
    from video import EXAMPLE, URL
    call(v.page, "/api/settings/load", {"path": str(EXAMPLE / "example.toml")})
    v.page.goto(URL + "?browser")  # the page reads the settings when it opens
    v.page.wait_for_function("window.FA")
    v.page.wait_for_timeout(1000)


def nucleus(v):
    """Where a nucleus is on the screen: the one nearest the middle of the viewer, from its outlines."""
    return tuple(v.page.evaluate("""() => {
      const vw = FA.viewer, r = vw.canvas.parentElement.getBoundingClientRect(), { s, tx, ty } = vw.view;
      const scr = (p) => [r.left + tx + p.cx * s, r.top + ty + p.cy * s];
      const inside = (p) => { const [x, y] = scr(p); return x > r.left + 80 && x < r.right - 80 && y > r.top + 80 && y < r.bottom - 80; };
      const mid = (p) => { const [x, y] = scr(p); return Math.hypot(x - (r.left + r.right) / 2, y - (r.top + r.bottom) / 2); };
      const p = [...vw.numbers.polys].filter(inside).sort((a, b) => mid(a) - mid(b))[0];
      return scr(p); }"""))


def film(v):
    page = v.page
    v.say("intro")
    v.caption("Your first analysis", 5000, top=True)
    v.move("#quick-folder", 1500)

    v.say("folder")
    v.highlight("#quick-folder", 2000)
    v.pause(1.2)
    v.dialog_answer([str(v.images)], 1800)
    v.click("#quick-folder")
    v.caption("Choose the folder in the dialog that opens", 1800)
    v.wait_for(THUMBS_READY, keep=2.5)

    v.say("pictures")
    v.highlight("#exp-images", 3000)
    v.move("#thumbs .pic")

    v.say("rename")
    v.type("#conditions input.name", "Irradiated")
    page.keyboard.press("Tab")

    v.say("open")
    v.click("#thumbs .pic", box=True)
    v.wait_for("!document.getElementById('page-analyze').hidden && window.FA.V.id", keep=2.0)

    v.say("settings")
    v.pause(2.2)
    v.highlight(v.field("Nuclei channel"), 2600)
    v.move(v.field("Nuclei channel").locator("input"))
    v.pause(2.0)
    v.highlight(page.locator("#settings .section", has=page.locator("h3", has_text="Nuclei / cells")).first.locator(".field").first, 2600)
    v.move(v.field("Method").locator("select"))

    v.say("foci-channels")
    group = page.locator("#settings .group").first
    group.evaluate("(g) => g.scrollIntoView({ block: 'start', behavior: 'smooth' })")
    v.pause(0.8)
    v.highlight(group.locator(".field", has=page.locator("label", has_text="Channel")).first, 1800)
    v.move(group.locator(".field", has=page.locator("label", has_text="Channel")).first.locator("input"))
    v.pause(1.2)
    v.highlight(group.locator(".field", has=page.locator("label", has_text="Foci size")).first, 1800)
    v.pause(1.6)
    v.highlight(group.locator(".field", has=page.locator("label", has_text="Threshold")).first, 1800)

    v.say("help")
    page.locator("#side").evaluate("(s) => s.scrollTo({ top: 0, behavior: 'smooth' })")
    v.pause(0.6)
    v.click(v.field("Nuclei channel").locator(".help"))
    v.wait_speech(0.8)
    v.pause(1.2)
    page.keyboard.press("Escape")

    v.say("preview")
    v.click("#analyze-now", caption="Analysis preview  (key A)")
    v.wait_for(PREVIEW_READY, keep=3.0)

    v.say("result")
    v.move("#canvas-wrap")
    v.pause(1.5)
    v.highlight("#canvas-wrap", 2500)

    v.say("zoom")
    v.wheel(nucleus(v), -5, 0.3)
    v.pause(0.8)

    v.say("cell")
    v.click(nucleus(v))
    v.pause(0.6)
    v.highlight(page.locator("#cell-info").locator("xpath=.."), 2600)

    v.say("run")
    v.click("#run", box=True)
    v.wait_for(RESULTS_OPEN, keep=3.0, timeout=900)

    v.say("results")
    v.pause(1.0)
    first = page.locator(".card.gp").first
    v.highlight(first, 3500)
    v.move(first.locator(".gp-plot"))

    v.say("enlarge")
    v.click(first.locator(".gp-btn", has_text="Enlarge"))
    v.pause(1.5)
    plot = page.locator(".card.gp.big .gp-plot").first
    b = plot.bounding_box()
    for fx, fy in ((0.42, 0.55), (0.47, 0.5), (0.55, 0.6)):
        v.move((b["x"] + fx * b["width"], b["y"] + fy * b["height"]), 900)
        v.pause(0.7)

    v.say("tables")
    v.move(page.get_by_role("button", name="Open results folder"))
    v.highlight(page.get_by_role("button", name="Open results folder"), 2500)
    v.caption("cells.tsv · foci.tsv", 3000)

    v.say("end")
    v.caption("bioimaging-nki.github.io/Foci-analyzer", 6000)
