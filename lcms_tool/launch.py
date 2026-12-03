"""Start the GUI in the default browser: `lcms-app`."""
import sys
from pathlib import Path


def main():
    from streamlit.web import cli as stcli

    app = Path(__file__).with_name("app.py")
    sys.argv = ["streamlit", "run", str(app), "--server.headless=false", "--browser.gatherUsageStats=false",
                "--server.maxUploadSize=1024", "--theme.base=light"]
    sys.exit(stcli.main())


if __name__ == "__main__":
    main()
