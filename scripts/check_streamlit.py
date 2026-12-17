"""GitHub Actions probe for the deployed Streamlit reference manager."""
import os
import re
import time


URL = "https://wheatgenetoolkit.streamlit.app/?tool=references"
STATUS = re.compile(r"WGT_REFS_V1 CS=(READY|BUSY|FAILED) FLD=(READY|BUSY|FAILED)\b")
WAKE = re.compile(r"get this app back up|wake up", re.I)


def check(page, url=URL):
    from playwright.sync_api import Error

    # The app can be inside a Community Cloud iframe. A healthy HTTP response
    # alone can also come from the sleep page or the previous deployment.
    deadline = time.monotonic() + 95 * 60
    last_seen = time.monotonic()
    reload_at = 0
    watching = False
    while time.monotonic() < deadline:
        now = time.monotonic()
        if now - last_seen > 10 * 60:
            raise RuntimeError("No reference status received for 10 minutes")
        if now >= reload_at:
            reload_at = now + 75
            watching = False
            try:
                page.goto(url, wait_until="domcontentloaded", timeout=60000)
            except Error as exc:
                print(f"Waiting for Streamlit: {type(exc).__name__}")
        for frame in page.frames:
            try:
                body = frame.locator("body").inner_text(timeout=5000)
                match = STATUS.search(body)
                if match:
                    print(match.group())
                    if "FAILED" in match.groups():
                        raise RuntimeError(f"Reference recovery failed: {match.group()}")
                    if match.groups() == ("READY", "READY"):
                        return match.group()
                    last_seen = time.monotonic()
                    # Refresh periodically if the websocket has disconnected.
                    if not watching:
                        reload_at = last_seen + 5 * 60
                        watching = True
                    break
                button = frame.get_by_role("button", name=WAKE).first
                if button.is_visible():
                    button.click(timeout=10000)
                    print("Requested Streamlit wake-up")
                    break
            except Error:
                # Frames detach while the host switches from sleep to the app.
                continue
        page.wait_for_timeout(15000)
    raise RuntimeError("Timed out waiting for both verified references")


def main():
    from playwright.sync_api import sync_playwright

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(headless=True)
        try:
            result = check(browser.new_page())
        finally:
            browser.close()
    if os.getenv("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as report:
            report.write(f"[参考基因组检查]({URL}) · {result}\n")


if __name__ == "__main__":
    main()
