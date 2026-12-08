@echo off
rem Double-click to start the LC-MS tool. It opens in your web browser.
cd /d "%~dp0"
if not exist ".venv\Scripts\lcms-app.exe" (
  echo First start: installing the tool. This takes a few minutes.
  python -m venv .venv || (echo Python 3.11 or later is not installed. Install it from python.org, then try again. & pause & exit /b 1)
  ".venv\Scripts\python.exe" -m pip install -e . || (echo The installation stopped. Check the internet connection, then try again. & pause & exit /b 1)
)
".venv\Scripts\lcms-app.exe"
pause
