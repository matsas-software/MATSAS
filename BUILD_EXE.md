# Build MATSAS.exe on Windows

1. Extract the complete MATSAS Release R2026.1 archive.
2. Open **Anaconda Prompt**.
3. Change to the extracted folder:

```bat
cd /d "C:\path\to\MATSAS_R2026.1"
```

4. Run:

```bat
BUILD_EXE_FROM_ANACONDA.bat
```

The builder creates or updates a dedicated Conda environment under `%LOCALAPPDATA%`, runs the automated tests, and builds:

```text
dist\MATSAS.exe
dist\MATSAS_R2026.1_Windows.zip
dist\MATSAS.exe.sha256
```

The executable embeds `assets\matsas_icon.ico`. MATSAS also sets an explicit Windows AppUserModelID at startup so this icon is displayed on the Windows taskbar.

The build log is `build_exe.log`.
