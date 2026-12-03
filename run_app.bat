@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH=%~dp0"
set "PYTHONNOUSERSITE=1"
python "%~dp0app.py"
if errorlevel 1 pause
endlocal
