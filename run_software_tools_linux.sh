#!/bin/bash
set -euo pipefail

echo "Creating and building Docker image for software tools."

TAG="software_tool"
CNAME="software_all_tools"

ROOT="$(pwd)"

# 1) Check workspace + required files
if [ ! -d "$ROOT/workspace" ]; then
  echo "[ERROR] Required folder 'workspace' does not exist."
  echo "Please ensure workspace with required files is present."
  exit 1
fi

if [ ! -d "$ROOT/workspace/utils" ]; then
  echo "[ERROR] Required folder 'workspace/utils' is missing."
  echo "Please add the 'utils' directory inside workspace."
  exit 1
fi

if [ ! -f "$ROOT/workspace/main.py" ]; then
  echo "[ERROR] Required file 'workspace/main.py' is missing."
  echo "Please add main.py inside workspace."
  exit 1
fi

echo "Verified workspace folder and required files are present."

# 2) Build docker image only if it doesn't exist
if ! docker image inspect "$TAG" >/dev/null 2>&1; then
  echo "Image '$TAG' not found. Building now..."
  docker build -t "$TAG" .
else
  echo "Image '$TAG' already exists. Skipping build."
fi

# 3) Stop/remove container if it exists
if docker ps --format '{{.Names}}' | grep -Fxq "$CNAME"; then
  docker stop "$CNAME" >/dev/null
fi
if docker ps -a --format '{{.Names}}' | grep -Fxq "$CNAME"; then
  docker rm "$CNAME" >/dev/null
fi

# 4) Run container
docker run -it --rm \
  --name "$CNAME" \
  -p 8888:8888 \
  -v "$ROOT/workspace:/workspace" \
  "$TAG"
