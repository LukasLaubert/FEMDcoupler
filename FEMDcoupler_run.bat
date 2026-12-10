@echo off
setlocal
set "PY=python"
python --version >nul 2>&1 || (py -3 --version >nul 2>&1 && set "PY=py -3")
%PY% "%~dp0FEMDcoupler_run.py" %*
set "rc=%errorlevel%"
if %rc% neq 0 pause
endlocal & exit /b %rc%