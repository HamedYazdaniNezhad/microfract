@echo off
rem MICRO-FRACT launcher for Windows: double-click to open the explorer.
rem First run: creates a private Python environment in this folder (needs Python 3.10+ and internet once).
cd /d "%~dp0"
if exist ".venv\Scripts\python.exe" goto run
where py >nul 2>nul && (set PY=py -3) || (set PY=python)
echo Setting up MICRO-FRACT in "%cd%\.venv" (first run only)...
%PY% -m venv .venv || goto nopy
".venv\Scripts\python.exe" -m pip install --upgrade pip >nul
".venv\Scripts\python.exe" -m pip install -e . || goto fail
:run
".venv\Scripts\python.exe" -m microfract gui %*
goto end
:nopy
echo Python 3.10 or newer was not found. Install it from https://www.python.org or use the MICRO-FRACT executable.
pause
goto end
:fail
echo Installation failed; see the messages above.
pause
:end
