"""Start the GUI in the default browser: `lcms-app`.

Runs Streamlit headless (this skips its first-run email prompt) on a free
local port, then opens the browser.
"""
import socket
import sys
import threading
import webbrowser
from pathlib import Path


def _free_port(start: int = 8501) -> int:
    for port in range(start, start + 50):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            if s.connect_ex(("127.0.0.1", port)) != 0:
                return port
    return start


def main():
    from streamlit.web import cli as stcli

    app = Path(__file__).with_name("app.py")
    port = _free_port()
    url = f"http://localhost:{port}"
    print(f"The LC-MS tool is starting at {url}. Keep this window open while you work.", flush=True)
    threading.Timer(3.0, webbrowser.open, args=(url,)).start()
    sys.argv = ["streamlit", "run", str(app), "--server.headless=true", f"--server.port={port}",
                "--server.address=localhost", "--browser.gatherUsageStats=false",
                "--server.maxUploadSize=1024", "--theme.base=light"]
    sys.exit(stcli.main())


if __name__ == "__main__":
    main()
