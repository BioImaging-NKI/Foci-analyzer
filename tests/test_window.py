"""The window (window.py and electron/): how it is found and started, what the server gives it, and how the installer
gets it. Whether the window itself opens: tools/check_window.py."""

import hashlib
import importlib.util
import json
import re
import sys
import threading
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import pytest

from foci_analyzer import cli, experiment, window

spec = importlib.util.spec_from_file_location("install", Path(__file__).parents[1] / "installer" / "install.py")
install = importlib.util.module_from_spec(spec)
spec.loader.exec_module(install)
STATIC = Path(window.__file__).parent / "static"


# ---- finding and starting it
def test_version_has_a_checksum_for_every_computer():
    want = json.loads((window.APP / "version.json").read_text(encoding="utf-8"))
    assert re.fullmatch(r"\d+\.\d+\.\d+", want["version"]) and window.version() == want["version"]
    assert set(want["sha256"]) == {f"{s}-{a}" for s in ("win32", "darwin", "linux") for a in ("x64", "arm64")}
    assert all(re.fullmatch(r"[0-9a-f]{64}", h) for h in want["sha256"].values())


def test_command(tmp_path, monkeypatch):
    monkeypatch.delenv("FOCI_ANALYZER_ELECTRON_ARGS", raising=False)
    monkeypatch.setattr(window, "needs_no_sandbox", lambda: False)
    cmd = window.command(Path("win.exe"), "http://127.0.0.1:8770/", tmp_path, 8770)
    assert cmd[:3] == ["win.exe", str(window.APP), "--url=http://127.0.0.1:8770/"]
    assert f"--data={tmp_path / 'window'}" in cmd and "--replace" not in cmd and "--no-sandbox" not in cmd
    other = window.command(Path("win.exe"), "http://127.0.0.1:8791/", tmp_path, 8791, replace=True)
    assert f"--data={tmp_path / 'window-8791'}" in other and "--replace" in other  # another port: a window of its own


def test_environment_lets_electron_be_a_window(monkeypatch):
    for name in ("ELECTRON_RUN_AS_NODE", "NODE_OPTIONS"):  # as in a terminal of VS Code
        monkeypatch.setenv(name, "1")
    assert not {"ELECTRON_RUN_AS_NODE", "NODE_OPTIONS"} & set(window.environment())


def test_without_electron_the_user_is_told(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("FOCI_ANALYZER_NO_BOX", "1")
    monkeypatch.setenv("FOCI_ANALYZER_ELECTRON", str(tmp_path / "gone.exe"))
    assert window.open_window("http://127.0.0.1:1/", tmp_path, 1) is None
    assert "not installed" in capsys.readouterr().out


def test_old_versions_are_removed_after_an_update(tmp_path, monkeypatch):
    monkeypatch.delenv("FOCI_ANALYZER_ELECTRON", raising=False)
    monkeypatch.setattr(window, "folder", lambda: tmp_path / "electron" / "2.0.0")
    for d in ("1.0.0", "2.0.0", "3.0.0.part"):
        (tmp_path / "electron" / d).mkdir(parents=True)
    assert window.remove_old() == []  # the new one is not complete: the old one stays
    exe = window.executable_in(tmp_path / "electron" / "2.0.0")
    exe.parent.mkdir(parents=True, exist_ok=True)
    exe.write_bytes(b"")
    assert window.remove_old() == ["1.0.0"]
    assert sorted(p.name for p in (tmp_path / "electron").iterdir()) == ["2.0.0", "3.0.0.part"]


# ---- the choices of a browser window of an earlier version
def test_choices_are_taken_over_once(tmp_path):
    ours, body = "http://127.0.0.1:8770", json.dumps({"fa.theme": "light", "other": "x", "fa.x": "</script>"}).encode()
    assert not window.keep_choices(tmp_path, body, "https://example.org", 8770)  # another page
    assert not window.keep_choices(tmp_path, b"no json", ours, 8770)
    assert window.keep_choices(tmp_path, body, ours, 8770)
    assert not window.keep_choices(tmp_path, body, ours, 8770)  # the first one counts
    script = window.choices_script(tmp_path)
    assert '"fa.theme": "light"' in script and "other" not in script and script.count("</script>") == 1
    assert window.choices_script(tmp_path) == ""  # from now on the window's own choices
    assert not window.keep_choices(tmp_path, body, ours, 8770)


def test_choices_that_come_too_late_do_not_count(tmp_path):
    """The window has been shown without them: what is chosen in it is not undone by a forgotten browser window."""
    assert window.choices_script(tmp_path) == ""
    assert not window.keep_choices(tmp_path, b'{"fa.theme": "light"}', "http://127.0.0.1:8770", 8770)


# ---- what the server answers
@pytest.fixture
def served(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import App, make_handler
    app = App()
    httpd = cli.LocalServer(("127.0.0.1", 0), make_handler(app))
    app.port = httpd.server_address[1]
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield app, f"http://127.0.0.1:{app.port}"
    httpd.shutdown()
    httpd.server_close()


def _get(url, agent="Mozilla/5.0", **headers):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": agent, **headers}), timeout=10) as r:
        return r.read().decode()


def test_the_page_belongs_in_the_window(served):
    app, url = served
    ours = "Mozilla/5.0 Chrome/140 Electron/45.8.1"
    page = _get(url + "/")
    assert "window of its own" in page and app.token not in page
    assert cli._already_running(url + "/")  # a second start still knows this program
    assert app.token in _get(url + "/?browser")  # tests and tools
    page = _get(url + "/", ours)
    assert app.token in page and "/static/app.js" in page and "{{" not in page
    page = _get(url + "/?view=results", ours)
    assert "/static/results-window.js" in page and "/static/app.js" not in page


def test_the_choices_wait_for_the_page_itself(served):
    """The starting window asks for "/" as well, until the program is there: that is not the page."""
    from foci_analyzer.server import home
    app, url = served
    ours = "Mozilla/5.0 Chrome/140 Electron/45.8.1"
    assert window.keep_choices(home(), b'{"fa.theme": "light"}', url, app.port)
    assert "fa.theme\": \"light" not in _get(url + "/", ours) + _get(url + "/?browser", **{"Sec-Fetch-Mode": "navigate"})
    assert "fa.theme\": \"light" in _get(url + "/", ours, **{"Sec-Fetch-Mode": "navigate"})
    assert "fa.theme\": \"light" not in _get(url + "/", ours, **{"Sec-Fetch-Mode": "navigate"})


def _post(app, url, path, body):
    req = urllib.request.Request(url + path, json.dumps(body).encode(), {"X-Token": app.token, "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=10) as r:
        return json.load(r)


def test_the_window_asks_for_a_folder(served, tmp_path):
    """Without a chosen path the answer is which dialog to show; nothing changes."""
    app, url = served
    out = _post(app, url, "/api/results/run", {"browse": True})
    assert out["choose"]["kind"] == "folder" and set(out) == {"choose"}


def test_work_is_finished_after_the_window_closed(served):
    app, _ = served
    assert not app.busy_without_window()
    app.install["running"] = True
    assert app.busy_without_window()
    app.install["running"] = False
    app.progress.running = True
    assert app.busy_without_window() and app.unused_for() == 0


def test_pasted_and_dropped_paths(tmp_path):
    (tmp_path / "x.tif").write_bytes(b"")
    r = experiment.existing([f'"{tmp_path / "x.tif"}"', str(tmp_path), str(tmp_path / "nope.tif"), ""])
    assert r == {"found": [str(tmp_path / "x.tif"), str(tmp_path)], "missing": [str(tmp_path / "nope.tif")], "folders": [str(tmp_path)]}


def test_menu_and_page_agree():
    """Every command of the menu bar (main.js) is one the page knows (app.js)."""
    main = (window.APP / "main.js").read_text(encoding="utf-8")
    page = (STATIC / "app.js").read_text(encoding="utf-8")
    sent = set(re.findall(r'\b(?:command|inMain)\("([\w-]+)"', main))
    known = page[page.index("const COMMANDS"):]
    assert sent and all(re.search(rf'["\s{{,]{re.escape(c)}"?\s*[:(,]', known) for c in sent), sent
    # the keys of the Analyze page in the menu: each one of the table KEYS
    keys = re.findall(r'\b(?:key|box)\("[^"]+", "([^"]+)"', main)
    table = page[page.index("const KEYS"):page.index("const MOUSE")]
    assert len(keys) > 20 and all(f'"{k}"' in table for k in keys), keys
    assert all(f'"{k}"' in main for k in re.findall(r'(\w)\s*:\s*"(?:show-|rings|smooth|live)', page))


def test_whats_new_and_the_files(served, tmp_path):
    app, url = served
    r = json.loads(_get_api(app, url, "/api/whats-new"))
    assert r["version"] and r["sections"] and all(x["text"] for x in r["sections"])
    with pytest.raises(urllib.error.HTTPError):
        _post(app, url, "/api/show", {"what": "image", "id": str(tmp_path / "not-in-the-experiment.tif")})


def _get_api(app, url, path):
    return _get(url + path, **{"X-Token": app.token})


# ---- the installer
def _mirror(folder: Path, monkeypatch, version="1.2.3", wrong=False) -> Path:
    """A source folder and a place to download from, with a small zip file as Electron."""
    here = install.electron_platform()
    zip_file = folder / "mirror" / f"v{version}" / f"electron-v{version}-{here}.zip"
    zip_file.parent.mkdir(parents=True)
    with zipfile.ZipFile(zip_file, "w") as z:
        z.writestr("electron.exe", b"exe")
        z.writestr("resources/default_app.asar", b"app")
    source = folder / "source"
    info = source / "src" / "foci_analyzer" / "electron" / "version.json"
    info.parent.mkdir(parents=True)
    digest = "0" * 64 if wrong else hashlib.sha256(zip_file.read_bytes()).hexdigest()
    info.write_text(json.dumps({"version": version, "sha256": {here: digest}}))
    monkeypatch.setenv("ELECTRON_MIRROR", (folder / "mirror").as_uri())
    monkeypatch.setattr(install, "branded_launcher", lambda src, dst, ico, info=None: dst.write_bytes(src.read_bytes()))
    monkeypatch.setattr(install, "say", lambda text="": None)
    return source


def test_the_installer_gets_the_window(tmp_path, monkeypatch):
    source = _mirror(tmp_path, monkeypatch)
    folder = install.install_window(tmp_path / "app", source)
    assert folder == tmp_path / "app" / "electron" / "1.2.3"
    assert (folder / ("Foci Analyzer.exe" if install.WINDOWS else "electron.exe")).read_bytes() == b"exe"
    assert (folder / "resources" / "default_app.asar").is_file()
    assert [p.name for p in folder.parent.iterdir()] == ["1.2.3"]  # no remains of the download
    monkeypatch.setenv("ELECTRON_MIRROR", "file:///nowhere")
    assert install.install_window(tmp_path / "app", source) == folder  # it is there: no download


def test_a_wrong_download_is_refused(tmp_path, monkeypatch):
    source = _mirror(tmp_path, monkeypatch, wrong=True)
    with pytest.raises(SystemExit, match="checksum"):
        install.install_window(tmp_path / "app", source)
    assert list((tmp_path / "app" / "electron").iterdir()) == []


def test_a_zip_file_stays_in_its_folder(tmp_path):
    with zipfile.ZipFile(tmp_path / "bad.zip", "w") as z:
        z.writestr("../outside/file.txt", b"x")
    with pytest.raises(SystemExit, match="outside"):
        install.unpack(tmp_path / "bad.zip", tmp_path / "in")


@pytest.mark.skipif(sys.platform != "win32", reason="Windows version information")
def test_version_information_can_be_read(tmp_path):
    """The Task Manager and the taskbar show the FileDescription."""
    import ctypes
    from ctypes import wintypes
    info = install.version_resource("Foci Analyzer", "2.0.0b29", "Foci Analyzer.exe")
    value, size = ctypes.c_void_p(), wintypes.UINT()
    block = ctypes.create_string_buffer(info + b"\0" * 2 * len(info))  # VerQueryValue wants some room after it
    assert ctypes.windll.version.VerQueryValueW(block, "\\StringFileInfo\\040904b0\\FileDescription", ctypes.byref(value), ctypes.byref(size))
    assert ctypes.wstring_at(value.value) == "Foci Analyzer"


@pytest.mark.skipif(sys.platform != "win32", reason="the Start-menu shortcut of the notices (Windows)")
def test_the_shortcut_of_the_notices_starts_foci_analyzer(tmp_path, monkeypatch):
    """Electron makes or rewrites the Start-menu shortcut "Foci Analyzer" for its notices, pointing at the program of
    that name one folder above its own; without one there, at Electron itself (its example page instead of Foci
    Analyzer). So the launcher is also put there."""
    target = tmp_path / "app"
    (target / ".venv" / "Scripts").mkdir(parents=True)
    (target / ".venv" / "Scripts" / "foci-analyzer-window.exe").write_bytes(b"launcher")
    (target / "electron" / "1.2.3").mkdir(parents=True)
    monkeypatch.setattr(install, "python_of", lambda venv: venv / "Scripts" / "python.exe")
    monkeypatch.setattr(install, "branded_launcher", lambda src, dst, ico, info=None: dst.write_bytes(src.read_bytes()) or True)
    install.shortcuts(target, desktop=False, menu=False)
    assert (target / "electron" / "Foci Analyzer.exe").read_bytes() == b"launcher"
    main = (window.APP / "main.js").read_text(encoding="utf-8")
    assert "noticesAllowed() && Notification.isSupported()" in main  # only where that shortcut is ours
    clsid = re.search(r'TOAST_CLSID = "(\{[0-9A-F-]+\})"', main)[1]  # the uninstaller removes its registration
    assert clsid in (Path(install.__file__).parent / "FociAnalyzer.iss").read_text(encoding="utf-8")
