"""Make an instruction video of Foci Analyzer (tools/video/MAINTAINING.md).

    <docs-env python> tools/video/make.py first_analysis            # voice, recording, assembly
    <docs-env python> tools/video/make.py first_analysis --voice    # only the voice (to listen to the lines)
    <docs-env python> tools/video/make.py first_analysis --assemble # only the assembly (new voice, same film)
    <docs-env python> tools/video/make.py first_analysis --lines    # the narration as a reading script

--assemble keeps the film, so it only fits when the new voice lines are not longer than the old ones;
otherwise make the whole video again (the window waits for each line).
"""

from __future__ import annotations

import argparse
import sys

import video


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("name", help="a video in tools/video/videos (without .py / .txt)")
    p.add_argument("--voice", action="store_true", help="only make the voice lines")
    p.add_argument("--assemble", action="store_true", help="only put film, voice and subtitles together again")
    p.add_argument("--lines", action="store_true", help="print the narration with its ids, to read it aloud")
    p.add_argument("--speaker", default="af_heart", help="Kokoro voice (af_heart, af_bella, bf_emma, am_michael, bm_george, …)")
    p.add_argument("--speed", type=float, default=1.0, help="speaking speed of the generated voice")
    p.add_argument("--headed", action="store_true", help="show the browser while recording")
    a = p.parse_args()
    lines = video.read_narration(a.name)
    if a.lines:
        for ln in lines:
            print(f"{ln.id}.wav\n    {ln.text}\n")
        return
    video.voice(a.name, lines, a.speaker, a.speed)
    if a.voice:
        print(f"lines in {video.WORK / 'voice-cache'}")
        return
    if not a.assemble:
        video.record(a.name, lines, a.headed)
    # another voice than the default gets a file of its own: <name>_<voice>.mp4
    video.assemble(a.name, lines, out_name=a.name if a.speaker == "af_heart" else f"{a.name}_{a.speaker}")


if __name__ == "__main__":
    sys.exit(main())
