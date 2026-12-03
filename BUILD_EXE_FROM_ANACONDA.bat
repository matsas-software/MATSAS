@echo off
setlocal EnableExtensions
REM Run pytest with -s: output capture stops the GUI qualification tests from starting a second Tk interpreter (init.tcl error).
set "PYTEST_ADDOPTS=-s"
cd /d "%~dp0"

set "LOG=%CD%\build_exe.log"
set "ENV_DIR=%LOCALAPPDATA%\MATSAS_BUILD_ENV"
set "DIST_DIR=%CD%\dist"

>"%LOG%" echo MATSAS Windows build
>>"%LOG%" echo Started: %DATE% %TIME%
>>"%LOG%" echo Project: %CD%
>>"%LOG%" echo Build environment: %ENV_DIR%

echo ============================================================
echo  MATSAS - Windows EXE builder
echo ============================================================
echo.

where conda >nul 2>nul
if errorlevel 1 (
    echo ERROR: conda was not found.
    echo Open Anaconda Prompt and run this file again.
    >>"%LOG%" echo ERROR: conda was not found.
    pause
    exit /b 1
)

if not exist "%ENV_DIR%\python.exe" (
    echo Creating the dedicated build environment...
    call conda create -y -p "%ENV_DIR%" -c conda-forge python=3.11 numpy scipy pandas matplotlib openpyxl xlrd pyinstaller pytest >>"%LOG%" 2>&1
    if errorlevel 1 goto :failed
) else (
    echo Updating required build packages...
    call conda install -y -p "%ENV_DIR%" -c conda-forge numpy scipy pandas matplotlib openpyxl xlrd pyinstaller pytest >>"%LOG%" 2>&1
    if errorlevel 1 goto :failed
)

if exist "%DIST_DIR%" rmdir /s /q "%DIST_DIR%"
if exist "%CD%\build\MATSAS" rmdir /s /q "%CD%\build\MATSAS"
mkdir "%DIST_DIR%"

echo Running scientific tests...
call conda run -p "%ENV_DIR%" --no-capture-output python build_support\run_qualification.py >>"%LOG%" 2>&1
if errorlevel 1 goto :failed

echo Building the executable...
call conda run -p "%ENV_DIR%" --no-capture-output python -m PyInstaller --noconfirm --clean MATSAS.spec >>"%LOG%" 2>&1
if errorlevel 1 goto :failed

if not exist "%DIST_DIR%\MATSAS.exe" goto :failed

copy /y README.md "%DIST_DIR%\README.md" >nul
copy /y MANUAL.md "%DIST_DIR%\MANUAL.md" >nul
copy /y TECHNICAL_DETAILS.md "%DIST_DIR%\TECHNICAL_DETAILS.md" >nul
powershell -NoProfile -ExecutionPolicy Bypass -Command ^
  "$files=@('%DIST_DIR%\MATSAS.exe','%DIST_DIR%\README.md','%DIST_DIR%\MANUAL.md','%DIST_DIR%\TECHNICAL_DETAILS.md');" ^
  "if(Test-Path '%DIST_DIR%\MATSAS_R2026.1_Windows.zip'){Remove-Item '%DIST_DIR%\MATSAS_R2026.1_Windows.zip' -Force};" ^
  "Compress-Archive -Path $files -DestinationPath '%DIST_DIR%\MATSAS_R2026.1_Windows.zip' -CompressionLevel Optimal;" ^
  "(Get-FileHash '%DIST_DIR%\MATSAS.exe' -Algorithm SHA256).Hash + '  MATSAS.exe' | Set-Content '%DIST_DIR%\MATSAS.exe.sha256'" >>"%LOG%" 2>&1
if errorlevel 1 goto :failed

>"%DIST_DIR%\BUILD_SUCCESS.txt" echo Build completed: %DATE% %TIME%
>>"%DIST_DIR%\BUILD_SUCCESS.txt" echo Executable: %DIST_DIR%\MATSAS.exe

echo.
echo BUILD COMPLETED SUCCESSFULLY
echo %DIST_DIR%\MATSAS.exe
echo.
start "" "%DIST_DIR%"
pause
exit /b 0

:failed
echo.
echo BUILD FAILED. Read:
echo %LOG%
>>"%LOG%" echo FAILED: %DATE% %TIME%
if not exist "%DIST_DIR%" mkdir "%DIST_DIR%"
>"%DIST_DIR%\BUILD_FAILED.txt" echo Build failed: %DATE% %TIME%
>>"%DIST_DIR%\BUILD_FAILED.txt" echo Full log: %LOG%
pause
exit /b 1
