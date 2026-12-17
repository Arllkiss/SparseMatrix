@echo off
chcp 65001 >nul
rem Сборка консольного приложения и тестов под Windows (GCC)
cd /d "%~dp0"
set GCC=gcc
if exist "w64devkit\w64devkit\bin\gcc.exe" set GCC=w64devkit\w64devkit\bin\gcc.exe
set SRC=src\matrix_service.c src\matrix_math.c

%GCC% -std=c11 -O2 -Wall -Wextra -Iinclude %SRC% app\main.c -o SparseMatrixApp.exe || goto error
%GCC% -std=c11 -O2 -Wall -Wextra -Iinclude %SRC% tests\tests_main.c -o SparseMatrixTests.exe || goto error

echo Сборка завершена: SparseMatrixApp.exe и SparseMatrixTests.exe
pause
exit /b 0

:error
echo Ошибка сборки
pause
exit /b 1
