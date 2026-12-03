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

# Build MATSAS on macOS and Linux

The workflow `.github/workflows/build-macos-linux.yml` builds MATSAS on GitHub's macOS (Apple silicon) and Ubuntu runners and attaches the archives to a release. It runs when a release is published, and it can be started by hand from the **Actions** tab (**Build macOS and Linux releases → Run workflow**) with the release tag, for example `R2026.1`.

To build locally instead, use Python 3.11 or newer with Tk, then run in this folder:

```sh
python -m pip install -r requirements.txt -r requirements-build.txt
python -m PyInstaller --noconfirm --clean MATSAS_unix.spec
```

The output is `dist/MATSAS.app` on macOS and `dist/MATSAS/MATSAS` on Linux.
