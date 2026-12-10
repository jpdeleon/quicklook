"""Offline GUI interaction tests.

They need the gui-test extra and a Chromium build:

    uv sync --extra gui --extra gui-test
    uv run playwright install chromium

Without playwright installed the whole module is skipped.
"""

from urllib.parse import urlsplit

import pytest

from quicklook import h5io
from quicklook.app import app as gui

pw = pytest.importorskip("playwright.sync_api")


@pytest.fixture(scope="module")
def browser():
    with pw.sync_playwright() as driver:
        browser = driver.chromium.launch()
        yield browser
        browser.close()


@pytest.fixture
def page(browser, tmp_path, monkeypatch):
    monkeypatch.setattr(gui, "OUTPUT_DIR", tmp_path)
    monkeypatch.setattr(gui, "jobs", {})
    client = gui.app.test_client()
    page = browser.new_page()

    def serve(route):
        request = route.request
        response = client.open(
            urlsplit(request.url).path,
            method=request.method,
            data=request.post_data,
            content_type=request.headers.get("content-type"),
        )
        route.fulfill(
            status=response.status_code, content_type=response.content_type, body=response.data
        )

    page.route("http://quicklook.test/**", serve)
    page.route_web_socket("**/ws/**", lambda ws: None)
    yield page
    page.close()


@pytest.mark.parametrize("accepted", [False, True], ids=["request-lost", "response-lost"])
def test_cancel_recovery(page, accepted):
    from threading import Event

    gui.jobs["A"] = {"status": "running", "cancel_event": Event()}
    page.goto("http://quicklook.test/")
    cancel = page.get_by_role("button", name="Cancel", exact=True)

    def disconnect(route):
        if accepted:
            response = gui.app.test_client().post("/cancel/A")
            assert response.get_json()["ok"]
        route.abort()

    page.route("**/cancel/A", disconnect)
    cancel.click()
    if not accepted:
        retry = page.get_by_role("button", name="Retry cancellation")
        pw.expect(retry).to_be_visible()
        # The job is still running, so the bar must not fall back to "queued".
        pw.expect(page.locator("#statusBar")).to_have_class("status-bar running")
        pw.expect(page.locator("#statusSpinner")).to_be_visible()
        assert page.evaluate("sessionStorage.getItem('ql-active-target')") == "A"
        page.unroute("**/cancel/A")
        retry.click()
    pw.expect(page.locator("#statusText")).to_have_text("Cancelled A")
    assert page.evaluate("sessionStorage.getItem('ql-active-target')") is None


def test_mixed_batch(page, monkeypatch):
    monkeypatch.setattr(gui, "_submit_job", lambda name, params: name)
    gui.jobs["Busy"] = {"status": "queued"}
    page.goto("http://quicklook.test/")
    page.get_by_role("button", name="Batch mode").click()
    page.locator("#batchTargets").fill("Ready, bad/name, Busy")
    page.get_by_role("button", name="Submit Batch").click()
    pw.expect(page.locator("#batchStatus")).to_have_text("1 submitted, 2 skipped")
    pw.expect(page.locator("#batchSkipped li")).to_have_text(
        ["bad/name — Invalid target name", "Busy — Already queued"]
    )


def test_gallery_keyboard(page, tmp_path):
    for name in ("A.png", "B.png"):
        (tmp_path / name).touch()
    page.goto("http://quicklook.test/gallery")
    opener = page.get_by_role("button", name="Open A.png")
    opener.press("Enter")
    dialog = page.get_by_role("dialog", name="A.png")
    pw.expect(dialog.get_by_role("button", name="Close viewer")).to_be_focused()
    page.keyboard.press("ArrowRight")
    pw.expect(page.get_by_role("dialog", name="B.png")).to_be_visible()
    page.keyboard.press("Tab")
    pw.expect(page.get_by_role("link", name="Download")).to_be_focused()
    page.keyboard.press("Escape")
    pw.expect(opener).to_be_focused()


@pytest.mark.parametrize("via_viewer", [True, False], ids=["viewer", "card"])
def test_gallery_delete_keeps_focus(page, tmp_path, via_viewer):
    for name in ("A.png", "B.png"):
        (tmp_path / name).touch()
    page.on("dialog", lambda dialog: dialog.accept())  # confirm() before delete
    page.goto("http://quicklook.test/gallery")
    if via_viewer:
        page.get_by_role("button", name="Open A.png").press("Enter")
        page.get_by_role("dialog", name="A.png").get_by_role("button", name="Delete").click()
    else:
        delete = page.get_by_role("button", name="Delete A.png")
        delete.focus()
        delete.press("Enter")
    pw.expect(page.get_by_role("button", name="Open A.png")).to_have_count(0)
    pw.expect(page.get_by_role("button", name="Open B.png")).to_be_focused()
    assert not (tmp_path / "A.png").exists()


def test_summary_keyboard(page, tmp_path):
    for name, sde in [("A", 10), ("B", 20)]:
        h5io.save(tmp_path / f"{name}_s12_pdcsap_sc_tls.h5", {"SDE": sde, "period": 2.5})
    page.goto("http://quicklook.test/tls-summary")
    header = page.get_by_role("columnheader", name="SDE", exact=True)
    sort = header.get_by_role("button")
    first_target = page.locator("#tlsTable tbody tr").first.locator("td").first
    for direction, target in [("descending", "B"), ("ascending", "A")]:
        sort.press("Enter")
        pw.expect(header).to_have_attribute("aria-sort", direction)
        pw.expect(first_target).to_have_text(f"{target}_s12_pdcsap_sc_tls")
    page.get_by_role("textbox", name="Filter by orbital period (days)").fill(">3")
    pw.expect(page.locator("#tlsTable tbody tr:visible")).to_have_count(0)
