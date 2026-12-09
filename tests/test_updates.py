"""The update check: versions, and which release counts (only those with the setup attached)."""

import json

from foci_analyzer import updates


def test_version_order():
    k = updates.version_key
    assert k("0.1.0.dev0") < k("0.1.0") < k("v0.1.1") < k("0.2.0") < k("1.0") < k("2.0.0rc1") < k("2.0.0")
    assert k("2.0.0.dev3") < k("2.0.0a1") < k("2.0.0b2") < k("2.0.0b10") < k("2.0.0rc1") < k("2.0.0rc2") < k("2.0.0")


def test_latest_skips_fiji_drafts_and_prereleases(tmp_path, monkeypatch):
    setup = [{"name": "FociAnalyzer-Setup-0.3.0.exe", "browser_download_url": "https://x/s.exe"}]
    releases = [
        {"tag_name": "v1.97", "assets": [{"name": "Foci_Analyzer.ijm"}], "body": "Fiji"},
        {"tag_name": "v0.2.0", "assets": setup, "body": "two", "zipball_url": "z2", "html_url": "h2"},
        {"tag_name": "v0.4.0", "assets": setup, "draft": True},
        {"tag_name": "v0.5.0", "assets": setup, "prerelease": True},
        {"tag_name": "v0.3.0", "assets": setup, "body": "three", "zipball_url": "z3", "html_url": "h3",
         "published_at": "2026-12-01T10:00:00Z"},
    ]
    f = tmp_path / "releases.json"
    f.write_text(json.dumps(releases), encoding="utf-8")
    monkeypatch.setenv("FOCI_ANALYZER_UPDATE_URL", f.as_uri())
    new = updates.latest()
    assert new["version"] == "0.3.0" and new["notes"] == "three" and new["source"].endswith("/archive/refs/tags/v0.3.0.zip") and new["date"] == "2026-12-01"


def test_latest_from_feed_when_rate_limited(tmp_path, monkeypatch):
    """The API's 60 requests an hour per address are used up (403): the releases feed of github.com instead."""
    import urllib.error
    feed = tmp_path / "releases.atom"
    entry = ('<entry><updated>{d}T00:00:00Z</updated><link rel="alternate" type="text/html" '
             'href="https://github.com/o/r/releases/tag/{t}"/><title>{t}</title><content type="html">{c}</content></entry>')
    notes = ("&lt;ul&gt;\n&lt;li&gt;\n&lt;p&gt;&lt;strong&gt;Clear all&lt;/strong&gt; empties\n"
             "the list.&lt;/p&gt;\n&lt;/li&gt;&lt;/ul&gt;")
    feed.write_text('<?xml version="1.0"?><feed xmlns="http://www.w3.org/2005/Atom">'
                    + entry.format(d="2026-12-05", t="v1.97", c="Fiji")
                    + entry.format(d="2026-12-04", t="v0.3.0", c=notes)
                    + entry.format(d="2026-12-01", t="v0.2.0", c="") + "</feed>", encoding="utf-8")

    def limited(*a, **k):
        raise urllib.error.HTTPError("u", 403, "rate limit exceeded", {}, None)
    monkeypatch.setattr(updates, "_latest_api", limited)
    monkeypatch.setenv("FOCI_ANALYZER_FEED_URL", feed.as_uri())
    monkeypatch.setattr(updates, "_exists", lambda url, timeout: "Setup-1.97" not in url)  # v1.97: the Fiji macro
    new = updates.latest()
    assert new["version"] == "0.3.0" and new["date"] == "2026-12-04" and new["notes"] == "- **Clear all** empties the list."
    assert new["setup"].endswith("/releases/download/v0.3.0/FociAnalyzer-Setup-0.3.0.exe")
    assert new["source"].endswith("/releases/download/v0.3.0/FociAnalyzer-0.3.0-source.zip")  # else the archive


def test_preferences_snooze_and_skip(tmp_path, monkeypatch):
    monkeypatch.setattr(updates, "__version__", "0.1.0")
    p = updates.Preferences(tmp_path / "updates.json")
    p.data["latest"] = {"version": "0.2.0"}
    assert p.show()
    p.data["skip"] = "0.2.0"
    assert not p.show()
    p.data.update(skip="", snooze_until=4e12)
    assert not p.show()
    p.save()
    assert updates.Preferences(tmp_path / "updates.json").data["snooze_until"] == 4e12


def test_update_downloads_the_attached_sources(tmp_path, monkeypatch):
    """A release with FociAnalyzer-<version>-source.zip attached: the update downloads that (GitHub counts it)."""
    setup = {"name": "FociAnalyzer-Setup-0.3.0.exe", "browser_download_url": "https://x/s.exe"}
    source = {"name": "FociAnalyzer-0.3.0-source.zip", "browser_download_url": "https://x/source.zip"}
    f = tmp_path / "releases.json"
    f.write_text(json.dumps([{"tag_name": "v0.3.0", "assets": [setup, source]}]), encoding="utf-8")
    monkeypatch.setenv("FOCI_ANALYZER_UPDATE_URL", f.as_uri())
    assert updates.latest()["source"] == "https://x/source.zip"


def test_update_of_a_release_without_attached_sources(tmp_path, monkeypatch):
    """Found in the feed, which does not list the files: a 404 for the attached sources means an older release,
    and GitHub's archive of the tag is downloaded instead."""
    import urllib.error
    import zipfile
    tried = []

    def download(url, dest, progress):
        tried.append(url)
        if "/releases/download/" in url:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        with zipfile.ZipFile(dest, "w") as z:
            z.writestr("Foci-analyzer-0.3.0/installer/install.py", "")

    started = []
    monkeypatch.setattr(updates, "download", download)
    monkeypatch.setattr(updates, "layout", lambda: {"target": tmp_path, "uv": tmp_path / "uv", "windows": False})
    monkeypatch.setattr(updates.subprocess, "Popen", lambda cmd, **k: started.append(cmd))
    updates.start({"version": "0.3.0", "source": updates.source_asset_url("v0.3.0")}, 8770, [], lambda d, t: None)
    assert tried == [updates.source_asset_url("v0.3.0"), updates.source_url("v0.3.0")]
    assert started and any(str(c).endswith("install.py") for c in started[0])
