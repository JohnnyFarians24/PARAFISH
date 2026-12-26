"""The References page (plan 3.4), read again every time it is opened."""

from __future__ import annotations

from typing import Any

from dash import Input, Output, html
from dash.exceptions import PreventUpdate


def _table(headers, rows):
    return html.Div(
        html.Table([html.Thead(html.Tr([html.Th(text) for text in headers])), html.Tbody(rows)], className="parafish-table"),
        style={"overflowX": "auto"},
    )


def installed_table():
    from databases.reference_store import overview

    rows = []
    for item in overview():
        state = html.Span("installed", className="badge badge-green") if item["installed"] else html.Span("not installed", className="badge badge-amber" if item["default"] else "badge")
        rows.append(html.Tr([
            html.Td([html.Div(item["title"]), html.Div(item["name"], className="mono-cell mini-note")]),
            html.Td(item["use"]),
            html.Td(state),
            html.Td(item["version"], className="mono-cell"),
            html.Td(f"{item['date']} · {item['size'] / 1e6:.0f} MB" if item["installed"] else "—"),
            html.Td(item["checked"] or "—"),
            html.Td(item["licence"]),
        ]))
    return _table(["Reference", "For", "", "Version", "Installed", "Checked against", "Licence"], rows)


def in_use_table():
    from core.cli import OK, _check_references

    rows = [
        html.Tr([html.Td(html.Span("in use" if level == OK else "missing", className=f"badge badge-{'green' if level == OK else 'amber'}")), html.Td(name), html.Td(text, className="mono-cell")])
        for level, name, text in _check_references() if name
    ]
    return _table(["", "Reference", ""], rows)


def register_callbacks(app: Any) -> None:
    @app.callback(
        Output("references-installed", "children"),
        Output("references-in-use", "children"),
        Input("url", "pathname"),
    )
    def _show(pathname):
        if pathname != "/references":
            raise PreventUpdate
        return installed_table(), in_use_table()
