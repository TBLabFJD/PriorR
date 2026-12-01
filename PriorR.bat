@echo off
rem Starts PriorR (Windows). Uses the R installed with PriorR (folder R next to this file), else an R
rem of the computer: https://cran.r-project.org/bin/windows/base/
setlocal
set "RSCRIPT="
if exist "%~dp0R\bin\Rscript.exe" set "RSCRIPT=%~dp0R\bin\Rscript.exe"
if not defined RSCRIPT (
  where Rscript >nul 2>nul && set "RSCRIPT=Rscript"
)
rem R recorded in the registry (installed for this user or for all)
if not defined RSCRIPT (
  for /f "tokens=2,*" %%A in ('reg query "HKCU\SOFTWARE\R-core\R" /v InstallPath 2^>nul ^| find "InstallPath"') do set "RSCRIPT=%%B\bin\Rscript.exe"
)
if not defined RSCRIPT (
  for /f "tokens=2,*" %%A in ('reg query "HKLM\SOFTWARE\R-core\R" /v InstallPath 2^>nul ^| find "InstallPath"') do set "RSCRIPT=%%B\bin\Rscript.exe"
)
rem R installed for all users or only for this user (the last folder found is the newest version)
if not defined RSCRIPT (
  for /d %%D in ("%ProgramFiles%\R\R-*") do set "RSCRIPT=%%D\bin\Rscript.exe"
)
if not defined RSCRIPT (
  for /d %%D in ("%LOCALAPPDATA%\Programs\R\R-*") do set "RSCRIPT=%%D\bin\Rscript.exe"
)
if not defined RSCRIPT (
  for /d %%D in ("%USERPROFILE%\Documents\R\R-*") do set "RSCRIPT=%%D\bin\Rscript.exe"
)
if not defined RSCRIPT (
  echo R is not installed. Install it from https://cran.r-project.org/bin/windows/base/
  pause
  exit /b 1
)
"%RSCRIPT%" "%~dp0launch.R"
if errorlevel 1 pause
