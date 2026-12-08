"""Gunicorn configuration for Render.

Render assigns a random port in $PORT and routes traffic to it; the app must
listen on 0.0.0.0. Keeping the bind here means the start command stays exactly:

    gunicorn app:app --workers 1 --threads 8 --timeout 120

Locally (no $PORT) it falls back to 8000.
"""
import os

bind = f"0.0.0.0:{os.environ.get('PORT', '8000')}"
# One process, 8 threads: the library cache and RDKit objects are shared by
# threads, and 5773 compounds do not need to be parsed once per worker.
workers = 1
threads = 8
timeout = 120
