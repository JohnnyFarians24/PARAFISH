"""Plan 4.2: gunicorn settings, all overridable from the environment (.env)."""

import os

# Not HOST: a Conda environment with compilers sets HOST to the build triple
# (x86_64-conda-linux-gnu), which is not an address.
bind = f"{os.environ.get('PARAFISH_HOST', '0.0.0.0')}:{os.environ.get('PORT', '8050')}"

# Without the worker (PARAFISH_RUN_MODE not "queue") a run lives in a thread of the web
# process, and the guard against two runs at once is per process: one process, then.
# With the worker, several processes may serve the pages.
_queue = os.environ.get("PARAFISH_RUN_MODE", "").strip().lower() == "queue"
workers = int(os.environ.get("PARAFISH_WEB_WORKERS", "2")) if _queue else 1
worker_class = "gthread"
threads = int(os.environ.get("PARAFISH_WEB_THREADS", "8"))

# Callbacks that read big tables, and the plain (non-chunked) upload, take time.
timeout = int(os.environ.get("PARAFISH_WEB_TIMEOUT", "600"))
graceful_timeout = 30
keepalive = 5

# Logs to stdout/stderr, where `docker compose logs` reads them.
accesslog = "-"
# The person is the one the HTTPS proxy let in (plan 4.3); "-" without the proxy.
access_log_format = '%(h)s %({x-parafish-user}i)s %(t)s "%(r)s" %(s)s %(b)s "%(f)s" "%(a)s"'
errorlog = "-"
loglevel = os.environ.get("PARAFISH_LOG_LEVEL", "info")
