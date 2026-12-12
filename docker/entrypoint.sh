#!/usr/bin/env bash
# Start a virtual X server for PyVista/VTK off-screen rendering, then exec the command.
if [[ -z "${DISPLAY:-}" ]]; then
    Xvfb :99 -screen 0 1920x1080x24 -nolisten tcp >/tmp/xvfb.log 2>&1 &
    export DISPLAY=:99
    sleep 1
fi
exec "$@"
