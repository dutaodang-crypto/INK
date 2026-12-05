@echo off
chcp 65001 >nul
cd /d "%~dp0"
rem Use the bundled Python from the portable package when present; fall back to system python.
set "PY=python"
if exist "%~dp0python\python.exe" set "PY=%~dp0python\python.exe"
if exist "%~dp0..\python\python.exe" set "PY=%~dp0..\python\python.exe"

"%PY%" -c "import numpy, scipy" >nul 2>nul
if errorlevel 1 (
  echo [HisMS] Python 3.10+ with numpy and scipy is required.
  echo [HisMS] Portable package: check that the python folder was fully extracted.
  echo [HisMS] Otherwise run: python -m pip install -r requirements.txt
  echo [HisMS] See README.md and the start guide in the package folder.
  pause
  exit /b 1
)

"%PY%" -X utf8 server.py
pause
