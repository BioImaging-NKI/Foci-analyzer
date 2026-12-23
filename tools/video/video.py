"""Instruction videos of Foci Analyzer: the voice, the recording of the window and the assembly (README in
tools/video/MAINTAINING.md). A video is two files in tools/video/videos/: <name>.txt, the narration (what is
said, line by line, each with an id) and <name>.py, the actions (what the mouse does while a line is said).

Timing: the voice comes first. Every line is spoken (Kokoro on this computer) or taken from a recording of
your own (<work>/voice/<name>/<id>.wav), and its length decides how long the window waits before the next line.
So a recorded voice replaces the generated one without changing the script: record, then make the video again.
"""

from __future__ import annotations

import base64
import hashlib
import json
import os
import re
import shutil
import subprocess
import time
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
WORK = Path(os.environ.get("FA_VIDEO_WORK", "D:/ClaudeProjects/fa_manual/video"))
PYTHON = os.environ.get("FA_PYTHON", str(ROOT / ".venv/Scripts/python.exe"))
EXAMPLE = Path(os.environ.get("FA_EXAMPLE", "D:/ClaudeProjects/fa_manual/example"))
INSTALLED = Path(os.environ.get("FA_INSTALLED", "D:/Software/FociAnalyzer"))
PORT = 8784
URL = f"http://127.0.0.1:{PORT}/"
SIZE = {"width": 1920, "height": 1080}
RATE = 48000  # Hz of the voice track
GAP = 0.45  # s of silence after each line before the next one starts

# Words the speech engine says wrongly, spelled as it should say them (only for the voice; the subtitles keep
# the real word).
SAY_AS = {
    r"\bnuclei\b": "nooklee-eye",
    r"\bNuclei\b": "Nooklee-eye",
    r"\bStarDist\b": "Star Dist",
    r"\.tsv\b": " dot T S V",
}


def ffmpeg() -> str:
    exe = shutil.which("ffmpeg")
    if exe:
        return exe
    import imageio_ffmpeg  # the ffmpeg that comes with the docs environment (MAINTAINING.md)
    return imageio_ffmpeg.get_ffmpeg_exe()


# ---------------------------------------------------------------------------------------------------- narration
@dataclass
class Line:
    id: str
    text: str
    audio: Path | None = None
    seconds: float = 0.0
    recorded: bool = False


def read_narration(name: str) -> list[Line]:
    """<name>.txt: blocks '[id]' followed by the text (lines are joined); '#' starts a comment line."""
    lines, cur = [], None
    for raw in (HERE / "videos" / f"{name}.txt").read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if s.startswith("#"):
            continue
        m = re.fullmatch(r"\[([\w-]+)\]", s)
        if m:
            cur = Line(m.group(1), "")
            lines.append(cur)
        elif s and cur:
            cur.text = f"{cur.text} {s}".strip()
    ids = [x.id for x in lines]
    if len(set(ids)) != len(ids):
        raise SystemExit(f"{name}.txt: an id is used twice")
    return lines


def _to_wav(src: Path, dst: Path) -> None:
    """Any recording (wav, flac, m4a, mp3) to mono 48 kHz, with the silence at both ends cut off."""
    trim = "silenceremove=start_periods=1:start_threshold=-45dB,areverse,silenceremove=start_periods=1:start_threshold=-45dB,areverse"
    subprocess.run([ffmpeg(), "-y", "-loglevel", "error", "-i", str(src), "-af", trim, "-ac", "1", "-ar", str(RATE), str(dst)],
                   check=True)


def voice(name: str, lines: list[Line], speaker: str = "af_heart", speed: float = 1.0) -> None:
    """Give every line its audio: your recording if there is one, otherwise Kokoro's (kept, by text and voice)."""
    import soundfile as sf
    rec_dir, cache = WORK / "voice" / name, WORK / "voice-cache"
    cache.mkdir(parents=True, exist_ok=True)
    kokoro = None
    for ln in lines:
        own = next((p for p in sorted(rec_dir.glob(f"{ln.id}.*")) if p.suffix.lower() in {".wav", ".flac", ".m4a", ".mp3", ".ogg"}), None) \
            if rec_dir.exists() else None
        if own:
            key = hashlib.sha1(f"{own.resolve()}|{own.stat().st_mtime}".encode()).hexdigest()[:16]
            out = cache / f"rec-{key}.wav"
            if not out.exists():
                _to_wav(own, out)
            ln.recorded = True
        else:
            said = ln.text
            for pat, rep in SAY_AS.items():
                said = re.sub(pat, rep, said)
            key = hashlib.sha1(f"{said}|{speaker}|{speed}".encode()).hexdigest()[:16]
            out = cache / f"tts-{key}.wav"
            if not out.exists():
                if kokoro is None:
                    from kokoro_onnx import Kokoro
                    kokoro = Kokoro(str(WORK / "tts" / "kokoro-v1.0.onnx"), str(WORK / "tts" / "voices-v1.0.bin"))
                samples, sr = kokoro.create(said, voice=speaker, speed=speed, lang="en-gb" if speaker.startswith("b") else "en-us")
                tmp = cache / f"tmp-{key}.wav"
                sf.write(tmp, samples, sr)
                _to_wav(tmp, out)
                tmp.unlink()
        ln.audio = out
        ln.seconds = sf.info(out).duration
    print(f"voice: {sum(x.recorded for x in lines)} of {len(lines)} lines recorded by you, "
          f"{sum(x.seconds for x in lines):.0f} s of speech")


# ---------------------------------------------------------------------------------------------------- recording
@dataclass
class Timeline:
    start: float = 0.0
    end: float = 0.0
    lines: list[tuple[str, float]] = field(default_factory=list)  # (id, time it starts)
    cuts: list[tuple[float, float]] = field(default_factory=list)  # waits left out of the video
    frames: list[tuple[float, str]] = field(default_factory=list)


class Director:
    """What a video script uses: say a line, move and click, box and caption, wait (and cut the wait)."""

    def __init__(self, page, lines: list[Line], frames_dir: Path, images: Path):
        self.page, self.images = page, images  # images: a fresh copy of the example images
        self.lines = {x.id: x for x in lines}
        self.tl = Timeline()
        self.speech_end = 0.0
        self.frames_dir = frames_dir
        self._n = 0
        self._cdp = None

    # -- the film
    def _frame(self, ev):
        self._n += 1
        path = self.frames_dir / f"{self._n:06d}.jpg"
        path.write_bytes(base64.b64decode(ev["data"]))
        self.tl.frames.append((ev["metadata"]["timestamp"], path.name))
        try:
            self._cdp.send("Page.screencastFrameAck", {"sessionId": ev["sessionId"]})
        except Exception:  # noqa: BLE001, S110 - the film ended while a frame was on its way
            pass

    def roll(self):
        self._cdp = self.page.context.new_cdp_session(self.page)
        self._cdp.on("Page.screencastFrame", self._frame)
        self._cdp.send("Page.startScreencast", {"format": "jpeg", "quality": 92, "maxWidth": SIZE["width"],
                                                "maxHeight": SIZE["height"], "everyNthFrame": 1})
        self.page.wait_for_timeout(300)
        self.tl.start = time.time()
        # a still window gives no frames: nudge the pointer so the film starts with a picture
        self.page.evaluate("() => FAV.jump(960, 700)")
        self.page.wait_for_timeout(400)

    def cut(self):
        self.wait_speech()
        self.page.wait_for_timeout(600)
        self.tl.end = time.time()
        self._cdp.send("Page.stopScreencast")
        self.page.wait_for_timeout(300)

    # -- the voice
    def say(self, id: str, wait: bool = False):
        """Start line `id` (after the previous one has ended). wait=True: the actions wait until it is said."""
        if id not in self.lines:
            raise SystemExit(f"no line [{id}] in the narration")
        self.wait_speech(GAP)
        now = time.time()
        print(f"  [{id}] at {now - self.tl.start:.1f} s", flush=True)
        self.tl.lines.append((id, now))
        self.speech_end = now + self.lines[id].seconds
        if wait:
            self.wait_speech()

    def wait_speech(self, after: float = 0.0):
        left = self.speech_end + after - time.time()
        if left > 0:
            self.page.wait_for_timeout(left * 1000)

    def pause(self, seconds: float):
        self.page.wait_for_timeout(seconds * 1000)

    # -- where things are
    def _box(self, target):
        if isinstance(target, tuple):
            return {"x": target[0] - 2, "y": target[1] - 2, "width": 4, "height": 4}
        loc = self.page.locator(target).first if isinstance(target, str) else target
        loc.scroll_into_view_if_needed()
        b = loc.bounding_box()
        if not b:
            raise RuntimeError(f"not visible: {target}")
        return b

    def field(self, label: str):
        """A setting on the Analyze page, by its label."""
        return self.page.locator("#settings .field", has=self.page.locator("label", has_text=label)).first

    # -- the mouse
    def move(self, target, ms: int | None = None):
        b = self._box(target)
        x, y = b["x"] + b["width"] / 2, b["y"] + b["height"] / 2
        x0, y0 = self.page.evaluate("() => FAV.at()")
        if ms is None:
            ms = int(min(1100, max(450, 0.55 * ((x - x0) ** 2 + (y - y0) ** 2) ** 0.5)))
        self.page.evaluate("([x, y, ms]) => FAV.move(x, y, ms)", [x, y, ms])
        self.page.mouse.move(x, y)  # the real pointer, for hover effects
        self.page.wait_for_timeout(120)
        return x, y

    def click(self, target, caption: str | None = None, box: bool = False, after: float = 0.4):
        if caption:
            self.caption(caption, 2200)
        if box:
            self.highlight(target, 1600)
        x, y = self.move(target)
        self.page.wait_for_timeout(150)
        self.page.evaluate("() => FAV.ripple()")
        self.page.mouse.click(x, y)
        self.page.wait_for_timeout(after * 1000)

    def type(self, target, text: str, delay: int = 90):
        self.click(target)
        self.page.keyboard.press("Control+A")
        self.page.keyboard.type(text, delay=delay)

    def wheel(self, target, notches: int, pause: float = 0.18):
        """Turn the mouse wheel over target: negative = towards you (zoom in, in the viewer)."""
        self.move(target)
        for _ in range(abs(notches)):
            self.page.mouse.wheel(0, 100 if notches > 0 else -100)
            self.page.wait_for_timeout(pause * 1000)

    def key(self, key: str, caption: str | None = None):
        if caption:
            self.caption(caption, 1800)
        self.page.keyboard.press(key)

    # -- marks
    def highlight(self, target, ms: int = 2500, dim: bool = False, pad: int = 0):
        b = self._box(target)
        self.page.evaluate("([x, y, w, h, ms, dim]) => FAV.box(x, y, w, h, ms, dim)",
                           [b["x"] - pad, b["y"] - pad, b["width"] + 2 * pad, b["height"] + 2 * pad, ms, dim])

    def caption(self, text: str, ms: int = 2500, top: bool = False):
        self.page.evaluate("([t, ms, top]) => FAV.caption(t, ms, top)", [text, ms, top])

    def dialog_answer(self, paths: list[str], ms: int = 1500):
        """The next file or folder dialog 'chooses' these paths after ms (a Windows dialog cannot be filmed)."""
        self.page.evaluate("([p, ms]) => { FAV.pick = { paths: p, ms }; }", [paths, ms])

    # -- waiting
    def wait_for(self, js: str, cut: bool = True, timeout: float = 600, keep: float = 1.0):
        """Wait until js is true in the page. cut: the wait is left out of the video, except its first `keep`
        seconds (and never while a line is being said)."""
        t0 = time.time()
        self.page.wait_for_function(js, timeout=timeout * 1000, polling=200)
        t1 = time.time()
        start = max(t0 + keep, self.speech_end + 0.3)
        if cut and t1 - start > 0.5:
            self.tl.cuts.append((start, t1))
            print(f"  cut {t1 - start:.1f} s of waiting")


# ---------------------------------------------------------------------------------------------------- the program
class Program:
    """A Foci Analyzer of its own (own home folder and port), with the networks of the installed copy."""

    def __init__(self, home: Path):
        self.home, self.proc, self.junctions = home, None, []

    def __enter__(self):
        self._unlink_left()  # left by a recording that was stopped
        for env in ("stardist-env", "networks-env", "cellpose4-env"):
            link, target = ROOT / env, INSTALLED / env
            if not link.exists() and target.exists():
                subprocess.run(["cmd", "/c", "mklink", "/J", str(link), str(target)], check=True, stdout=subprocess.DEVNULL)
                self.junctions.append(link)
        (WORK / "junctions.txt").write_text("\n".join(map(str, self.junctions)), encoding="utf-8")
        if self.home.exists():
            shutil.rmtree(self.home)
        self.proc = subprocess.Popen([PYTHON, "-m", "foci_analyzer", "--port", str(PORT), "--no-browser", "--home", str(self.home)],
                                     cwd=ROOT, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for _ in range(150):
            try:
                urllib.request.urlopen(URL, timeout=1).read(100)
                return self
            except OSError:
                time.sleep(0.2)
        self.__exit__()
        raise SystemExit("Foci Analyzer did not start")

    def __exit__(self, *exc):
        if self.proc:
            try:
                urllib.request.urlopen(urllib.request.Request(URL + "api/quit", method="POST"), timeout=2)
            except OSError:
                pass
            time.sleep(0.5)
            self.proc.kill()
        self._unlink_left()

    @staticmethod
    def _unlink_left():
        """Remove the junctions this tool made (listed in junctions.txt), never others."""
        note = WORK / "junctions.txt"
        if note.exists():
            for line in note.read_text(encoding="utf-8").splitlines():
                link = Path(line)
                if line and link.is_junction():
                    os.rmdir(link)
            note.unlink()


def call(page, path: str, body: dict | None = None):
    """An API request from inside the page (it holds the token)."""
    return page.evaluate("""async ([path, body]) => {
      const r = await fetch(path, { method: body ? 'POST' : 'GET', body: body ? JSON.stringify(body) : undefined,
        headers: { 'X-Token': window.TOKEN, 'Content-Type': 'application/json' } });
      const j = await r.json(); if (!r.ok) throw new Error(j.error); return j; }""", [path, body])


def record(name: str, lines: list[Line], headed: bool = False) -> Path:
    """Play the video's script in a fresh Foci Analyzer and film it; returns the folder with the frames."""
    import importlib.util

    from playwright.sync_api import sync_playwright
    spec = importlib.util.spec_from_file_location(f"video_{name}", HERE / "videos" / f"{name}.py")
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)

    out = WORK / "build" / name
    frames = out / "frames"
    if out.exists():
        shutil.rmtree(out)
    frames.mkdir(parents=True)
    # the example images in a folder of their own, so every recording starts without results
    example = WORK / "example" / name
    if example.exists():
        shutil.rmtree(example)
    images = example / "Example images"  # the experiment is named after this folder
    images.mkdir(parents=True)
    for f in sorted((EXAMPLE / "images").glob("*.tif")):
        shutil.copy2(f, images / f.name)

    with Program(WORK / "home") as _, sync_playwright() as pw:
        browser = pw.chromium.launch(channel="msedge", headless=not headed)
        context = browser.new_context(viewport=SIZE, device_scale_factor=1, color_scheme="light")
        context.add_init_script(path=str(HERE / "overlay.js"))
        page = context.new_page()
        page.goto(URL + "?browser")  # the page of the window in a browser
        page.wait_for_function("window.FA")
        v = Director(page, lines, frames, images)
        if hasattr(script, "prepare"):
            script.prepare(v, call)  # settings and state before the film starts
        v.roll()
        try:
            script.film(v)
        except Exception:
            page.screenshot(path=str(out / "failed.png"))  # what the window showed when it went wrong
            raise
        v.cut()
        tl = v.tl
        browser.close()
    (out / "timeline.json").write_text(json.dumps(tl.__dict__, indent=1), encoding="utf-8")
    unused = set(v.lines) - {i for i, _ in tl.lines}
    if unused:
        print(f"  lines never said: {', '.join(sorted(unused))}")
    print(f"recorded: {tl.end - tl.start:.0f} s, {len(tl.frames)} frames, {sum(b - a for a, b in tl.cuts):.0f} s cut")
    return out


# ---------------------------------------------------------------------------------------------------- assembly
def _srt_time(t: float) -> str:
    ms = round(t * 1000)
    return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"


def assemble(name: str, lines: list[Line], fps: int = 30, out_name: str | None = None) -> Path:
    """Frames + voice + subtitles → <work>/out/<out_name or name>.mp4 and .srt."""
    import numpy as np
    import soundfile as sf
    out_dir, build, out = WORK / "out", WORK / "build" / name, out_name or name
    out_dir.mkdir(parents=True, exist_ok=True)
    tl = json.loads((build / "timeline.json").read_text(encoding="utf-8"))
    cuts = sorted(tl["cuts"])

    def shown(t: float) -> float:  # recording time → video time
        cut = sum(min(b, t) - a for a, b in cuts if t > a)
        return t - tl["start"] - cut

    # picture: every frame lasts until the next one (left-out waits get no time)
    frames = sorted((t, f) for t, f in tl["frames"] if t >= tl["start"] - 0.5)
    ends = [t for t, _ in frames[1:]] + [tl["end"]]
    total = shown(tl["end"])
    with open(build / "frames.txt", "w", encoding="utf-8") as fh:
        last = None
        for (t, f), e in zip(frames, ends, strict=True):
            d = shown(e) - max(0.0, shown(t))
            if d <= 0.0005:
                continue
            fh.write(f"file 'frames/{f}'\nduration {d:.4f}\n")
            last = f
        fh.write(f"file 'frames/{last}'\n")  # the concat format needs the last file twice

    # voice: every line at its moment
    by_id = {x.id: x for x in lines}
    track = np.zeros(int((total + 1) * RATE), dtype=np.float32)
    subs = []
    for id, t in tl["lines"]:
        ln = by_id[id]
        audio, _ = sf.read(ln.audio, dtype="float32")
        at = shown(t)
        i = int(at * RATE)
        track[i:i + len(audio)] += audio[: max(0, len(track) - i)]
        subs.append((at, ln))
    peak = float(np.abs(track).max()) or 1.0
    sf.write(build / "voice.wav", track * (0.89 / peak), RATE)

    # subtitles: a line is split into its sentences, each shown for its share of the line's time
    srt, n = [], 0
    for at, ln in subs:
        parts = [s for s in re.split(r"(?<=[.!?])\s+", ln.text) if s]
        weight = [len(s) + 10 for s in parts]
        t = at
        for s, w in zip(parts, weight, strict=True):
            d = ln.seconds * w / sum(weight)
            n += 1
            srt.append(f"{n}\n{_srt_time(t)} --> {_srt_time(t + d)}\n{s}\n")
            t += d
    (out_dir / f"{out}.srt").write_text("\n".join(srt), encoding="utf-8")

    mp4 = out_dir / f"{out}.mp4"
    subprocess.run([ffmpeg(), "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(build / "frames.txt"),
                    "-i", str(build / "voice.wav"), "-i", str(out_dir / f"{out}.srt"),
                    "-map", "0:v", "-map", "1:a", "-map", "2:s",
                    "-vf", f"fps={fps},scale=1920:1080:flags=lanczos:in_range=pc:out_range=tv,format=yuv420p",
                    "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc", "bt709", "-color_range", "tv",
                    "-c:v", "libx264", "-preset", "slow", "-crf", "18", "-tune", "stillimage",
                    "-c:a", "aac", "-b:a", "192k", "-c:s", "mov_text", "-metadata:s:s:0", "language=eng",
                    "-t", f"{total:.3f}", "-movflags", "+faststart", str(mp4)], check=True, cwd=build)
    print(f"video: {mp4} ({total:.0f} s)\nsubtitles: {out_dir / f'{out}.srt'}")
    return mp4
