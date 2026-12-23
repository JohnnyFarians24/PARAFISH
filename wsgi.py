"""Plan 4.2: the production entry point, served by gunicorn (gunicorn.conf.py).

``python app.py`` is the Flask development server, for one person at a desk: one process,
no timeouts, the warning not to use it in production. On a shared server gunicorn serves
the same Flask/Dash application. The runs do not depend on it: with the worker
(PARAFISH_RUN_MODE=queue) they run in processes of their own.
"""

from __future__ import annotations

from app import create_app, reconcile_at_startup

app = create_app()
# The error overlay stays on, as in app.py: a crashed callback must stay visible, not
# leave a panel silently empty. Werkzeug's debugger stays off: it must never be reachable.
app.enable_dev_tools(debug=False, dev_tools_ui=True, dev_tools_props_check=False, dev_tools_hot_reload=False)
reconcile_at_startup()
server = app.server
# Dash registers the JavaScript files it may serve while it renders the first page. With
# several gunicorn processes, a browser can ask one process for a script the page from
# another process listed, before this one rendered anything ("dash is not a registered
# library"). Rendering the page once here, in every process, registers them up front.
with server.test_client() as _client:
    _client.get("/")
