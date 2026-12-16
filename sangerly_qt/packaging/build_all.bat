@echo off
rem Membuat exe (dist_qt\SangeRly) dari folder induk yang berisi app.R. Jalankan dari folder sangerly_qt:  packaging\build_all.bat
rem Syarat: dist\Sangerly (hasil desktop\build_portable.R) sudah ada di folder induk.
set "ROOT=%~dp0..\.."
pushd "%~dp0.."
python packaging\build_exe.py --portable "%ROOT%\dist\Sangerly" --app "%ROOT%" --tools "%ROOT%"
if errorlevel 1 (popd & pause & exit /b 1)
echo.
echo Berikutnya: compile packaging\installer_qt.iss di Inno Setup, atau (bertanda tangan) packaging\sign_and_build.ps1
popd
pause
