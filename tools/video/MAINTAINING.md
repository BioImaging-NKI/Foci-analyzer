# Instruction videos of Foci Analyzer

Short videos (YouTube, linked from the manual) that show how to operate the program. Like the screenshots of
the manual (`tools/manual/MAINTAINING.md`) they are made by a script, so a video is made again after a change
to the window.

## How a video is described

Two files in `tools/video/videos/` per video:

- `<name>.txt`, the **narration**: blocks `[id]` + text, one per spoken line. Short, plain sentences in the
  terms of the manual ("analysis", never "run"). This is also the text to read aloud when recording a voice.
- `<name>.py`, the **actions**: `prepare(v, call)` (state before the film starts, e.g. the example settings)
  and `film(v)`, a list of steps with the `Director` `v` (`video.py`):
  `v.say(id)` starts a line; `v.click(target, caption=…, box=True)`, `v.move`, `v.type`, `v.wheel`, `v.key`;
  `v.highlight(target)` (box), `v.caption(text)`; `v.dialog_answer(paths)` (what a Windows file dialog
  "chooses": those dialogs cannot be filmed); `v.wait_for(js)` waits for the program and cuts the wait out of
  the video; `v.pause(s)`. A target is a CSS selector, a Playwright locator, or a point `(x, y)`.

## How timing works

The voice comes first. Every line gets its audio (see below) before the recording; `v.say(id)` waits until the
previous line has ended (+ 0.45 s), and the actions after it run while the line is said. Waits for the program
(segmentation, Analyze all images) are cut out (`v.wait_for`, never while a line is spoken). The assembly
places each line at the moment it was started in the recording, minus the cuts.

## The voice

- Generated on this computer with **Kokoro** (`kokoro-onnx`, voice `af_heart`; `--speaker`, `--speed`).
  Nothing leaves the computer. Words it says wrongly are respelled in `SAY_AS` in `video.py` (only for the voice;
  the subtitles keep the real word).
- **Your own voice**: `make.py <name> --lines` prints the lines with their file names. Record each line as
  `<work>/voice/<name>/<id>.wav` (also .flac, .m4a, .mp3; silence at the ends is cut off). A recorded line
  replaces the generated one; lines without a recording stay generated. Then make the whole video again: the
  window waits for the length of each line. `--assemble` (keep the film, only new voice) fits only when no line
  became longer.
- Generated lines are kept in `<work>/voice-cache` (by text and voice), so an unchanged line is not spoken again.

## Make a video

```powershell
D:\ClaudeProjects\fa_manual\docs-env\Scripts\python.exe tools/video/make.py first_analysis
```

Starts a Foci Analyzer of its own (port 8784, home `<work>/home`, made new every time), with junctions to the
installed networks (`stardist-env`, `networks-env`, `cellpose4-env` next to `.venv`; made and removed by the tool,
listed in `<work>/junctions.txt` until removed), copies the example images to a fresh folder, films the window
headless at 1920 × 1080 (Edge, Chrome DevTools screencast; `--headed` to watch), and assembles. About 3-4
minutes for the pilot. On failure `<work>/build/<name>/failed.png` shows the window.

Output, not in git: `<work>/out/<name>.mp4` (H.264 + AAC, subtitles inside) and `<name>.srt` (upload it to
YouTube separately). `<work>` is `D:/ClaudeProjects/fa_manual/video` (`FA_VIDEO_WORK`); the example is
`FA_EXAMPLE` (`D:/ClaudeProjects/fa_manual/example`, see `tools/manual/MAINTAINING.md`); `FA_PYTHON` the Python
of Foci Analyzer (default `.venv`), `FA_INSTALLED` the installed copy with the networks.

## Tools (in the docs environment)

`uv pip install --python docs-env/Scripts/python.exe imageio-ffmpeg kokoro-onnx soundfile` (ffmpeg comes with
`imageio-ffmpeg`; an `ffmpeg` on the PATH is used first). Kokoro's model: `kokoro-v1.0.onnx` and
`voices-v1.0.bin` from the release `model-files-v1.0` of github.com/thewh1teagle/kokoro-onnx, in `<work>/tts`.

## Videos

| Video | Follows | Notes |
|---|---|---|
| `first_analysis` | `manual/start/first-analysis.md` | example settings loaded before the film (step 3 is shown, not set) |

Candidates: setting the foci threshold, conditions and replicates, deconvolution, time-lapse tracking.

After a change of the window: make the videos that show it again, watch them, and upload the new version.
