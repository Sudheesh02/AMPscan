#!/usr/bin/env bash
# One origin for judges: http://localhost:3000
# Next.js proxies /api/* → FastAPI :8000
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PY:-/home/sudheesh02/miniforge3/envs/amp-data/bin}"
export PATH="$PY:$PATH"

API_PID=""
cleanup() {
  if [[ -n "$API_PID" ]] && kill -0 "$API_PID" 2>/dev/null; then
    kill "$API_PID" 2>/dev/null || true
    wait "$API_PID" 2>/dev/null || true
  fi
}
trap cleanup EXIT INT TERM

if ! curl -sf http://127.0.0.1:8000/health >/dev/null 2>&1; then
  echo "starting FastAPI on :8000"
  (cd "$ROOT" && uvicorn main:app --app-dir services/predict_api --host 127.0.0.1 --port 8000) &
  API_PID=$!
  ready=0
  for _ in $(seq 1 30); do
    if ! kill -0 "$API_PID" 2>/dev/null; then
      echo "ERROR: FastAPI exited prematurely" >&2
      exit 1
    fi
    if curl -sf http://127.0.0.1:8000/health >/dev/null 2>&1; then
      ready=1
      break
    fi
    sleep 0.5
  done
  if [[ "$ready" -ne 1 ]]; then
    echo "ERROR: FastAPI did not become healthy on :8000 within 15s" >&2
    exit 1
  fi
else
  echo "FastAPI already on :8000"
fi

cd "$ROOT/frontend"
echo "open http://localhost:3000  (API is /api on the same origin)"
npm run dev
