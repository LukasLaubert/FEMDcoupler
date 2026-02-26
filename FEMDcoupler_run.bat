@echo off
setlocal
python FEMDcoupler_run.py %*
if %errorlevel% neq 0 pause
endlocal