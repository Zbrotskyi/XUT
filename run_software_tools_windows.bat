@echo off
echo Creating and building Docker image for software tools.

set TAG=software_tool
set CNAME=software_all_tools


REM 1. Check workspace folder and required files
if not exist "%cd%\workspace" (
    echo [ERROR] Required folder 'workspace' does not exist.
    echo Please ensure workspace with required files is present.
    goto :error
)

if not exist "%cd%\workspace\utils" (
    echo [ERROR] Required folder 'workspace\utils' is missing.
    echo Please add the 'utils' directory inside workspace.
    goto :error
)

if not exist "%cd%\workspace\main.py" (
    echo [ERROR] Required file 'workspace\main.py' is missing.
    echo Please add main.py inside workspace.
    goto :error
)

echo Verified workspace folder and required files are present.

REM 2. Build docker image only if it doesn't exist
docker image inspect %TAG% >NUL 2>&1
if errorlevel 1 (
    echo Image '%TAG%' not found. Building now...
    docker build -t %TAG% . || goto :error
) else (
    echo Image '%TAG%' already exists. Skipping build.
)

REM 3. Run container

docker ps -a --format "{{.Names}}" | findstr /I /C:"%CNAME%" >NUL 2>&1
if not errorlevel 1 (
    docker stop %CNAME% >NUL 2>&1
    docker rm %CNAME% >NUL 2>&1
)


docker run -it --rm ^
  --name %CNAME% ^
  -p 8888:8888 ^
  -v "%cd%\workspace:/workspace" ^
  software_tool || goto :error

goto :eof

:error
echo.
echo [ERROR] Something went wrong while preparing, building, or running the container.
echo Check the error message above.
pause
