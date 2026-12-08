"""Production launcher: serve the Flask app with waitress.

Why not `python app.py`? That runs Flask's built-in DEVELOPMENT server, which
is single-process, dies silently, and restarts from scratch on every code
change. Waitress is a production-grade pure-Python WSGI server that works
well on Windows: multi-threaded, stable, and it stays up.

Usage:
    python run_server.py
    # or double-click / run:  start_server.ps1   (kills stale instances first)

Health check:  http://127.0.0.1:5000/health
Logs:          %LOCALAPPDATA%\\Temp\\opencode\\server.{out,err}.log
"""
import logging
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from app import app as application  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s %(levelname)s %(message)s',
)
log = logging.getLogger('server')


if __name__ == '__main__':
    from waitress import serve

    import app as _app

    # Warm the library cache BEFORE accepting connections: the first request
    # would otherwise pay the full parse + fingerprint cost (~5 s for 5773
    # compounds) while the user stares at a spinner.
    _t0 = time.time()
    try:
        _lib = _app._library()
        log.info('Library warmed: %d compounds in %.2f s',
                 len(_lib), time.time() - _t0)
    except Exception as exc:  # never block the boot on a cache warm-up error
        log.warning('Library warm-up failed (%s) - will load lazily', exc)

    log.info('Serving pharma_library on http://127.0.0.1:5000 '
             '(waitress, threads=8)')
    serve(application, host='127.0.0.1', port=5000, threads=8)
