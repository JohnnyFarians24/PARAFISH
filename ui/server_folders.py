"""Samples page: load FASTQ files from a folder on the server, in place (plan 3.5).

The browser upload carries every byte through the page and failed above about 150 MB; a
laboratory server already holds the reads. The administrator lists the folders PARAFISH may
read (``PARAFISH_DATA_ROOTS``, core/data_roots.py); here they are browsed and a folder's FASTQ
files become samples that point at the files where they are. Nothing is copied or changed.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from dash import ALL, Input, Output, State, callback_context, dcc, html, no_update
from dash.exceptions import PreventUpdate

from core import data_roots


def _size(size: int) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1024
    return f"{size:.1f} TB"


def server_folder_card() -> html.Div:
    return html.Div(
        [
            html.Div("From a folder on the server", className="param-section-title"),
            html.Div(
                "For large runs: the FASTQ files are read where they are, in a data folder of the server, without "
                "passing through the browser or being copied. The browser upload above is for small sets "
                "(a few hundred MB).",
                className="empty-state-sub",
            ),
            html.Div(
                [
                    dcc.Dropdown(id="server-root", options=[], value=None, clearable=False, placeholder="data folder", style={"width": "280px"}),
                    html.Button("Up", id="btn-server-up", className="btn-parafish btn-secondary", style={"marginLeft": "8px"}),
                    html.Button("Load the FASTQ files of this folder", id="btn-server-load", className="btn-parafish", disabled=True, style={"marginLeft": "8px"}),
                ],
                className="control-row",
                style={"marginTop": "6px"},
            ),
            html.Div(id="server-folder-path", className="mini-note", style={"marginTop": "4px"}),
            html.Div(id="server-folder-listing", style={"maxHeight": "280px", "overflowY": "auto", "marginTop": "6px"}),
            dcc.Store(id="store-server-folder", storage_type="memory"),
        ],
        className="card card-body",
    )


def _listing(path: str):
    try:
        entries = data_roots.list_folder(path)
    except data_roots.OutsideDataRoots as exc:
        return html.Div(str(exc), className="badge badge-red"), 0
    folders = [entry for entry in entries if entry.is_dir]
    files = [entry for entry in entries if not entry.is_dir]
    children = [
        html.Button(
            f"📁 {entry.name}" + (f"  ({entry.fastq_inside} FASTQ)" if entry.fastq_inside else ""),
            id={"type": "server-subfolder", "path": entry.path},
            className="btn-link",
            style={"display": "block", "textAlign": "left", "border": "none", "background": "none", "padding": "2px 0", "cursor": "pointer", "color": "var(--accent, #58a6ff)"},
        )
        for entry in folders
    ]
    if files:
        total = sum(entry.size for entry in files)
        children.append(html.Div(f"{len(files)} FASTQ file(s), {_size(total)}:", className="mini-note", style={"marginTop": "6px"}))
        children.extend(html.Div(f"{entry.name}  ·  {_size(entry.size)}", style={"fontSize": "12px", "fontFamily": "monospace"}) for entry in files[:200])
        if len(files) > 200:
            children.append(html.Div(f"… and {len(files) - 200} more", className="mini-note"))
    if not children:
        children = [html.Div("No sub-folders or FASTQ files here.", className="empty-state-sub")]
    return html.Div(children), len(files)


def register_callbacks(app: Any, samples_from_files, project_run_dir) -> None:
    """``samples_from_files`` and ``project_run_dir`` come from the samples callbacks (no import cycle)."""

    @app.callback(
        Output("server-root", "options"),
        Output("server-root", "value"),
        Output("server-folder-path", "children", allow_duplicate=True),
        Input("url", "pathname"),
        prevent_initial_call="initial_duplicate",
    )
    def _roots(_pathname):
        roots = data_roots.data_roots()
        if not roots:
            return [], None, (
                "No data folders are configured. The administrator sets PARAFISH_DATA_ROOTS (see "
                "docs/install_lab_server.md) to the folders holding the reads."
            )
        labels = data_roots.root_labels()
        return [{"label": labels.get(root, str(root)), "value": str(root)} for root in roots], str(roots[0]), no_update

    @app.callback(
        Output("store-server-folder", "data"),
        Input("server-root", "value"),
        Input("btn-server-up", "n_clicks"),
        Input({"type": "server-subfolder", "path": ALL}, "n_clicks"),
        State("store-server-folder", "data"),
        prevent_initial_call=True,
    )
    def _navigate(root, _up, _clicks, current):
        trigger = callback_context.triggered_id
        if trigger == "server-root":
            return {"root": root, "path": root}
        current = current or {"root": root, "path": root}
        if trigger == "btn-server-up":
            path = Path(current["path"])
            if str(path) == current["root"]:
                raise PreventUpdate
            return {**current, "path": str(path.parent)}
        if isinstance(trigger, dict) and trigger.get("type") == "server-subfolder":
            if not callback_context.triggered[0].get("value"):  # the buttons being drawn, not clicked
                raise PreventUpdate
            return {**current, "path": trigger["path"]}
        raise PreventUpdate

    @app.callback(
        Output("server-folder-listing", "children"),
        Output("server-folder-path", "children"),
        Output("btn-server-load", "disabled"),
        Output("btn-server-load", "children"),
        Input("store-server-folder", "data"),
    )
    def _show(current):
        if not current or not current.get("path"):
            raise PreventUpdate
        listing, files = _listing(current["path"])
        label = f"Load the {files} FASTQ file(s) of this folder" if files else "No FASTQ files in this folder"
        return listing, current["path"], files == 0, label

    @app.callback(
        Output("store-samples", "data", allow_duplicate=True),
        Output("store-run-config", "data", allow_duplicate=True),
        Output("samples-upload-status", "children", allow_duplicate=True),
        Input("btn-server-load", "n_clicks"),
        State("store-server-folder", "data"),
        State("store-project", "data"),
        State("store-samples", "data"),
        prevent_initial_call=True,
    )
    def _load(n_clicks, current, project_data, existing_samples_data):
        if not n_clicks or not current:
            raise PreventUpdate
        try:
            files = data_roots.fastq_files(current["path"])
        except data_roots.OutsideDataRoots as exc:
            return no_update, no_update, html.Div(str(exc), className="status-pill badge badge-red")
        if not files:
            return no_update, no_update, html.Div("No FASTQ files in this folder.", className="status-pill")
        run_root = project_run_dir(project_data)
        run_root.mkdir(parents=True, exist_ok=True)
        return samples_from_files(files, run_root, project_data, existing_samples_data, "Loaded in place from the server", None, current["path"])
