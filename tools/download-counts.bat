@echo off
rem How often each release was downloaded: the setup (new installations) and the sources (updates).
where uv >nul 2>nul
if %errorlevel%==0 (
  uv run --no-project python "%~dp0download-counts.py"
) else (
  python "%~dp0download-counts.py"
)
echo.
pause
