"""Samples page: fill the host, type and other fields of many samples at once (plan tasks 1.6 / 5.2).

Three ways, from the most to the least automatic:

1. a sample sheet (Excel/CSV) with a host column, matched to the loaded samples;
2. a dictionary of the laboratory's codes (``APTL = Trisopterus luscus``), written once and
   kept in the browser, which turns the sheet's codes into species;
3. one species for the selected samples.

Nothing is written before the preview: every sample shows what will happen and why, and
only the rows marked "will be filled" (or "will replace", with overwrite on) are applied.
The logic is in ``core.sample_sheet``; this module is only the interface.
"""

from __future__ import annotations

import base64
from functools import lru_cache
from typing import Any

from dash import Input, Output, State, callback_context, dcc, html, no_update
from dash.exceptions import PreventUpdate

from core import sample_sheet as sheet

_BADGE = {
    sheet.OK: "badge-green",
    sheet.OVERWRITE: "badge-amber",
    sheet.UNCHANGED: "badge-teal",
    sheet.KEEP_EXISTING: "badge-blue",
    sheet.CONTROL: "badge-purple",
}
_LABEL = {
    sheet.OK: "fill",
    sheet.OVERWRITE: "replace",
    sheet.UNCHANGED: "same",
    sheet.KEEP_EXISTING: "kept",
    sheet.NO_ROW: "not in sheet",
    sheet.AMBIGUOUS: "ambiguous",
    sheet.CONFLICT: "conflict",
    sheet.UNKNOWN_CODE: "unknown code",
    sheet.NOT_IN_TAXONOMY: "not in NCBI",
    sheet.NO_HOST: "no host",
    sheet.CONTROL: "control",
}
# Problems first, so the user sees what needs a decision without scrolling.
_ORDER = [
    sheet.CONFLICT,
    sheet.AMBIGUOUS,
    sheet.UNKNOWN_CODE,
    sheet.NOT_IN_TAXONOMY,
    sheet.NO_HOST,
    sheet.NO_ROW,
    sheet.OVERWRITE,
    sheet.KEEP_EXISTING,
    sheet.OK,
    sheet.UNCHANGED,
    sheet.CONTROL,
]


def host_card():
    return html.Div(
        [
            html.Div("Sample sheet", className="param-section-title"),
            html.Div(
                "Fill many samples at once from the sheet the lab already keeps (Excel or CSV, one row per sample): the "
                "host, the sample type (sample, extraction / PCR / field blank, negative or positive control), tissue, "
                "individual, site, date, and any other column (Season, Group...) as a field you can group by. Say once "
                "what each host code means. With the columns r1 and r2 (the names of the FASTQ files), the sheet also makes "
                "the samples. Nothing is written before you see the preview below.",
                className="empty-state-sub",
            ),
            html.Div(
                [
                    html.Button("Download a template", id="btn-sheet-template", className="btn-parafish btn-secondary"),
                    dcc.Download(id="download-sheet-template"),
                ],
                style={"marginTop": "6px"},
            ),
            html.Div(
                [
                    html.Div(
                        [
                            dcc.Upload(
                                id="upload-sample-sheet",
                                accept=".xlsx,.xlsm,.xls,.csv,.tsv,.txt",
                                children=html.Div(["Sample sheet: drop it here or ", html.A("browse")], className="upload-zone-text"),
                                className="upload-zone",
                                style={"padding": "14px"},
                            ),
                            html.Div(id="host-sheet-status", className="empty-state-sub", style={"marginTop": "6px"}),
                        ],
                        style={"flex": "1 1 280px"},
                    ),
                    html.Div(
                        [
                            html.Label("Host codes (one per line, kept in this browser)"),
                            dcc.Textarea(
                                id="host-dictionary",
                                placeholder="APTL = Trisopterus luscus\nGBMM = Merluccius merluccius\nSAC = Aphanopus carbo",
                                persistence=True,
                                persistence_type="local",
                                style={"width": "100%", "height": "104px", "fontFamily": "monospace", "fontSize": "12px"},
                            ),
                            html.Div(id="host-dictionary-status", className="empty-state-sub"),
                        ],
                        style={"flex": "1 1 280px"},
                    ),
                ],
                style={"display": "flex", "gap": "16px", "flexWrap": "wrap", "marginTop": "8px"},
            ),
            dcc.Checklist(
                id="host-overwrite",
                options=[{"label": " Replace hosts already typed", "value": "overwrite"}],
                value=[],
                style={"marginTop": "8px"},
            ),
            html.Div(
                [
                    html.Div(id="sheet-samples-preview"),
                    html.Button("Make the samples", id="btn-sheet-samples", className="btn-parafish", disabled=True, style={"marginTop": "8px"}),
                ],
                id="sheet-samples-block",
                style={"display": "none"},
            ),
            html.Div(id="sheet-samples-result", style={"marginTop": "6px"}),
            html.Div(id="host-import-preview", style={"marginTop": "8px"}),
            html.Div(id="details-import-preview", style={"marginTop": "8px"}),
            html.Button("Apply", id="btn-apply-hosts", className="btn-parafish", disabled=True, style={"marginTop": "8px"}),
            html.Div(
                [
                    html.Label("Or one species for the selected samples", style={"marginRight": "8px"}),
                    dcc.Input(id="host-bulk-value", type="text", placeholder="Genus species, or a code", debounce=False, style={"width": "220px"}),
                    html.Button("Apply to selected", id="btn-host-selected", className="btn-parafish", style={"marginLeft": "8px"}),
                ],
                className="control-row",
                style={"marginTop": "12px"},
            ),
            html.Div(id="host-import-result", style={"marginTop": "6px"}),
            html.Div(
                [
                    html.Label("Group samples by", style={"marginRight": "8px"}),
                    dcc.Dropdown(id="group-by-field", options=[], value=None, placeholder="a column of the sheet", style={"width": "240px"}),
                ],
                className="control-row",
                style={"marginTop": "12px"},
                title="Sets every sample's Group (used by the ordination, PERMANOVA and the grouped tables) from a column of the sheet.",
            ),
            html.Div(id="group-by-result", className="empty-state-sub"),
            dcc.Store(id="store-sample-sheet", storage_type="memory"),
        ],
        className="card card-body",
    )


@lru_cache(maxsize=2)
def _spine_for(taxdump: str):
    from databases.taxonomy_spine import Spine, spine_db_for

    return Spine(spine_db_for(taxdump))


def _spine():
    """The NCBI spine when a taxdump is configured; species are then checked against it."""
    from core.config import get_db_paths

    taxdump = getattr(get_db_paths(), "taxdump", None)
    if not taxdump:
        return None
    try:
        return _spine_for(str(taxdump))
    except Exception:
        return None


def _reading_from_store(data) -> sheet.SheetReading:
    reading = sheet.SheetReading(notes=list((data or {}).get("notes") or []))
    for row in (data or {}).get("rows") or []:
        reading.rows.append(sheet.SheetRow(row["sheet"], row["line"], row["sample"], list(row["hosts"]), dict(row.get("fields") or {}), dict(row.get("reads") or {})))
    return reading


def _preview(plan, notes, has_spine: bool):
    counts = sheet.summary(plan)
    chips = [
        html.Span(f"{count} {_LABEL[status]}", className=f"badge {_BADGE.get(status, 'badge-red')}", style={"marginRight": "6px"})
        for status, count in sorted(counts.items(), key=lambda item: _ORDER.index(item[0]))
    ]
    check = "Species checked against the NCBI taxonomy." if has_spine else "No NCBI taxdump configured: species spelling is not checked."
    rows = sorted(plan, key=lambda row: (_ORDER.index(row.status), row.label))
    table = html.Table(
        [
            html.Thead(html.Tr([html.Th(name) for name in ("Sample", "Now", "Host from the sheet", "", "Why", "Sheet row")])),
            html.Tbody(
                [
                    html.Tr(
                        [
                            html.Td(row.label),
                            html.Td(row.current or "—"),
                            html.Td(html.I(row.species) if row.species else "—"),
                            html.Td(html.Span(_LABEL[row.status], className=f"badge {_BADGE.get(row.status, 'badge-red')}")),
                            html.Td(row.message, style={"fontSize": "12px"}),
                            html.Td(row.source or "—", style={"fontSize": "11px", "opacity": 0.8}),
                        ]
                    )
                    for row in rows
                ]
            ),
        ],
        className="parafish-table",
    )
    return html.Div(
        [
            html.Div(chips, style={"marginBottom": "6px"}),
            *[html.Div(note, className="mini-note") for note in notes],
            html.Div(check, className="empty-state-sub"),
            html.Div(table, style={"maxHeight": "360px", "overflowY": "auto", "marginTop": "6px"}),
        ]
    )


def _details_preview(plan):
    """What the sheet gives besides the host: one line per sample with a change or a problem."""
    shown = [row for row in plan if row.changes or row.problems]
    if not plan:
        return None
    problems = sum(1 for row in plan if row.problems)
    head = html.Div(
        [
            html.Span(f"{sum(1 for row in plan if row.changes)} with new details", className="badge badge-green", style={"marginRight": "6px"}),
            html.Span(f"{problems} with problems (those fields are not applied)", className="badge badge-red") if problems else None,
        ],
        style={"marginBottom": "6px"},
    )
    if not shown:
        return html.Div([head, html.Div("The samples already have what the sheet says.", className="empty-state-sub")])
    rows = sorted(shown, key=lambda row: (not row.problems, row.label))
    table = html.Table(
        [
            html.Thead(html.Tr([html.Th(name) for name in ("Sample", "Type and fields", "Problems", "Sheet row")])),
            html.Tbody(
                [
                    html.Tr(
                        [
                            html.Td(row.label),
                            html.Td("; ".join(row.changes) or "—", style={"fontSize": "12px"}),
                            html.Td("; ".join(row.problems) or "—", style={"fontSize": "12px", "color": "var(--danger, #b42318)" if row.problems else None}),
                            html.Td(row.source or "—", style={"fontSize": "11px", "opacity": 0.8}),
                        ]
                    )
                    for row in rows
                ]
            ),
        ],
        className="parafish-table",
    )
    return html.Div([html.Div("Type and other columns", className="param-section-title"), head, html.Div(table, style={"maxHeight": "300px", "overflowY": "auto"})])


def _plan_samples(sheet_data, folder, samples_data, dictionary_text):
    """The samples the sheet makes from the files at hand: uploaded, or in the server folder that is open."""
    from core import data_roots, sheet_samples

    reading = _reading_from_store(sheet_data)
    at_hand = [item for item in (samples_data or {}).get("files") or [] if item.get("filename") and item.get("path")]
    looked_in = ["the files loaded on this page"] if at_hand else []
    path = (folder or {}).get("path")
    if path:
        try:
            at_hand += data_roots.fastq_files(path, recursive=True)
            looked_in.append(f"{path} and its sub-folders")
        except data_roots.OutsideDataRoots:
            pass
    dictionary, _ = sheet.parse_dictionary(dictionary_text or "")
    results = sheet_samples.plan_samples(reading, sheet_samples.Files(at_hand, data_roots.resolve_within), dictionary, _spine())
    return results, looked_in, at_hand


def _samples_preview(results, looked_in):
    made = [result for result in results if result.sample]
    wrong = [result for result in results if result.errors]
    warned = [result for result in made if result.warnings]
    pairs = sum(1 for result in made if result.sample["mode"] == "PE")
    chips = [html.Span(f"{len(made)} sample(s) ready", className=f"badge {'badge-green' if made else 'badge-red'}", style={"marginRight": "6px"})]
    if made:
        chips.append(html.Span(f"{pairs} with R1 and R2, {len(made) - pairs} with one file", className="badge badge-blue", style={"marginRight": "6px"}))
    if wrong:
        chips.append(html.Span(f"{len(wrong)} with mistakes: not made", className="badge badge-red", style={"marginRight": "6px"}))
    if warned:
        chips.append(html.Span(f"{len(warned)} with a field left out", className="badge badge-amber"))
    where = f"Files looked for in: {'; '.join(looked_in)}." if looked_in else "No files at hand: load them above, or open their folder in “From a folder on the server”."

    def line(result):
        sample = result.sample or {}
        files = " + ".join(filter(None, (sample.get("r1"), sample.get("r2")))) or "—"
        about = " · ".join(filter(None, (sample.get("marker"), sample.get("sample_type"), sample.get("host"))))
        notes = "; ".join(result.errors + result.warnings)
        return html.Tr([
            html.Td(result.label), html.Td(files, style={"fontSize": "12px"}), html.Td(about or "—", style={"fontSize": "12px"}),
            html.Td(notes or "—", style={"fontSize": "12px", "color": "var(--danger, #b42318)" if result.errors else None}),
            html.Td(result.where, style={"fontSize": "11px", "opacity": 0.8}),
        ])

    shown = wrong + warned + [result for result in made if not result.warnings]
    table = html.Table([
        html.Thead(html.Tr([html.Th(name) for name in ("Sample", "Files", "Marker, type, host", "Problems", "Sheet row")])),
        html.Tbody([line(result) for result in shown]),
    ], className="parafish-table")
    return html.Div([
        html.Div("Samples from the sheet", className="param-section-title"), html.Div(chips, style={"marginBottom": "6px"}),
        html.Div(where, className="mini-note"), html.Div(table, style={"maxHeight": "360px", "overflowY": "auto", "marginTop": "6px"}),
    ])


def register_callbacks(app: Any) -> None:
    from ui.callbacks_samples import remember_samples

    @app.callback(
        Output("sheet-samples-preview", "children"),
        Output("sheet-samples-block", "style"),
        Output("btn-sheet-samples", "children"),
        Output("btn-sheet-samples", "disabled"),
        Input("store-sample-sheet", "data"),
        Input("store-server-folder", "data"),
        Input("store-samples", "data"),
        Input("host-dictionary", "value"),
    )
    def _preview_samples(sheet_data, folder, samples_data, dictionary_text):
        from core.sheet_samples import has_files

        if not sheet_data or not has_files(_reading_from_store(sheet_data)):
            return None, {"display": "none"}, "Make the samples", True
        results, looked_in, _ = _plan_samples(sheet_data, folder, samples_data, dictionary_text)
        made, wrong = sum(1 for result in results if result.sample), sum(1 for result in results if result.errors)
        label = f"Make the {made} sample(s)" + (f", without the {wrong} with mistakes" if made and wrong else "") if made else "No sample to make"
        return _samples_preview(results, looked_in), {"marginTop": "8px"}, label, not made

    @app.callback(
        Output("store-samples", "data", allow_duplicate=True),
        Output("store-run-config", "data", allow_duplicate=True),
        Output("sheet-samples-result", "children"),
        Input("btn-sheet-samples", "n_clicks"),
        State("store-sample-sheet", "data"),
        State("store-server-folder", "data"),
        State("store-samples", "data"),
        State("host-dictionary", "value"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _make_samples(n_clicks, sheet_data, folder, samples_data, dictionary_text, project_data):
        from ui.callbacks_samples import store_made_samples

        if not n_clicks or not sheet_data:
            raise PreventUpdate
        results, _, at_hand = _plan_samples(sheet_data, folder, samples_data, dictionary_text)
        made = [result.sample for result in results if result.sample]
        if not made:
            raise PreventUpdate
        store, run_config = store_made_samples(made, at_hand, project_data, samples_data)
        left = sum(1 for result in results if result.errors)
        message = f"{len(made)} sample(s) made from the sheet." + (f" {left} with mistakes were not made; they are listed above." if left else "")
        return store, run_config, html.Div(message, className="status-pill")

    @app.callback(
        Output("store-sample-sheet", "data"),
        Output("host-sheet-status", "children"),
        Output("host-dictionary", "value"),
        Input("upload-sample-sheet", "contents"),
        State("upload-sample-sheet", "filename"),
        State("host-dictionary", "value"),
        prevent_initial_call=True,
    )
    def _read_sheet(contents, filename, dictionary_text):
        if not contents:
            raise PreventUpdate
        data = base64.b64decode(contents.split(",", 1)[1])
        reading = sheet.read_sample_sheet(data, filename or "sheet.xlsx")
        stored = {
            "filename": filename,
            "rows": [{"sheet": row.sheet, "line": row.line, "sample": row.sample, "hosts": row.hosts, "fields": row.fields, "reads": row.reads} for row in reading.rows],
            "notes": reading.notes,
        }
        columns = sorted({key for row in reading.rows for key in row.fields}, key=lambda key: (key not in sheet.KNOWN_FIELDS, key.lower()))
        status = f"{filename}: {len(reading.rows)} rows with a sample name."
        if columns:
            status += f" Columns besides the host: {', '.join(columns)}."
        # Codes the dictionary does not cover yet are added as empty lines to fill in.
        dictionary, _ = sheet.parse_dictionary(dictionary_text or "")
        missing = sheet.codes_without_species(reading, dictionary)
        new_text = no_update
        if missing:
            lines = (dictionary_text or "").rstrip("\n")
            new_text = (lines + "\n" if lines else "") + "\n".join(f"{code} = " for code in missing)
            status += f" Write the species for: {', '.join(missing)}."
        return stored, status, new_text

    @app.callback(
        Output("download-sheet-template", "data"),
        Input("btn-sheet-template", "n_clicks"),
        prevent_initial_call=True,
    )
    def _template(n_clicks):
        if not n_clicks:
            raise PreventUpdate
        return {"content": sheet.template_csv(), "filename": "parafish_sample_sheet.csv", "type": "text/csv"}

    @app.callback(
        Output("details-import-preview", "children"),
        Input("store-sample-sheet", "data"),
        Input("store-samples", "data"),
    )
    def _preview_details(sheet_data, samples_data):
        samples = (samples_data or {}).get("samples") or []
        if not sheet_data or not samples:
            return None
        plan, _ = sheet.plan_details(_reading_from_store(sheet_data), samples)
        return _details_preview(plan)

    @app.callback(
        Output("group-by-field", "options"),
        Input("store-samples", "data"),
    )
    def _group_fields(samples_data):
        samples = (samples_data or {}).get("samples") or []
        return [{"label": name, "value": name} for name in sheet.field_names(samples)]

    @app.callback(
        Output("store-samples", "data", allow_duplicate=True),
        Output("group-by-result", "children"),
        Input("group-by-field", "value"),
        State("store-samples", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _group_by(field_name, samples_data, project_data):
        samples = (samples_data or {}).get("samples") or []
        if not field_name or not samples:
            raise PreventUpdate
        count = sheet.group_by(samples, field_name)
        groups = sorted({sample["group"] for sample in samples if sample.get("group")})
        shown = ", ".join(groups[:8]) + (f" and {len(groups) - 8} more" if len(groups) > 8 else "")
        return remember_samples(project_data, {**samples_data, "samples": samples}), f"{count} sample(s) grouped by {field_name}: {shown}."

    @app.callback(
        Output("host-import-preview", "children"),
        Output("btn-apply-hosts", "children"),
        Output("btn-apply-hosts", "disabled"),
        Output("host-dictionary-status", "children"),
        Input("store-sample-sheet", "data"),
        Input("host-dictionary", "value"),
        Input("host-overwrite", "value"),
        Input("store-samples", "data"),
    )
    def _preview_import(sheet_data, dictionary_text, overwrite, samples_data):
        dictionary, problems = sheet.parse_dictionary(dictionary_text or "")
        dictionary_status = " · ".join(problems) if problems else (f"{len(dictionary)} code(s) defined." if dictionary else "")
        samples = (samples_data or {}).get("samples") or []
        if not sheet_data or not samples:
            hint = "Load the samples and a sample sheet to see what would be filled." if not sheet_data else "Load the FASTQ files first."
            return html.Div(hint, className="empty-state-sub"), "Apply", True, dictionary_status
        spine = _spine()
        reading = _reading_from_store(sheet_data)
        plan, notes = sheet.plan_import(reading, samples, dictionary, spine, overwrite=bool(overwrite))
        applied = sum(1 for row in plan if row.status in sheet.APPLIED)
        details = sum(1 for row in sheet.plan_details(reading, samples)[0] if row.changes)
        parts = [f"{applied} host(s)"] if applied else []
        parts += [f"details of {details} sample(s)"] if details else []
        label = f"Apply {' and '.join(parts)}" if parts else "Nothing to apply"
        if not any(row.hosts for row in reading.rows):
            return None, label, not parts, dictionary_status
        return _preview(plan, notes, spine is not None), label, not parts, dictionary_status

    @app.callback(
        Output("store-samples", "data", allow_duplicate=True),
        Output("host-import-result", "children"),
        Input("btn-apply-hosts", "n_clicks"),
        Input("btn-host-selected", "n_clicks"),
        State("store-sample-sheet", "data"),
        State("host-dictionary", "value"),
        State("host-overwrite", "value"),
        State("host-bulk-value", "value"),
        State("store-samples", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _apply(n_sheet, n_selected, sheet_data, dictionary_text, overwrite, bulk_value, samples_data, project_data):
        trigger = (callback_context.triggered or [{}])[0].get("prop_id", "").split(".")[0]
        samples = (samples_data or {}).get("samples") or []
        if not samples:
            raise PreventUpdate
        dictionary, _ = sheet.parse_dictionary(dictionary_text or "")
        spine = _spine()
        if trigger == "btn-apply-hosts":
            if not sheet_data:
                raise PreventUpdate
            # The plan is recomputed from the same inputs the preview showed.
            reading = _reading_from_store(sheet_data)
            # Types first: a sample the sheet calls a blank then gets no host.
            details = sheet.apply_details(sheet.plan_details(reading, samples)[0], samples)
            plan, _ = sheet.plan_import(reading, samples, dictionary, spine, overwrite=bool(overwrite))
            changed = sheet.apply_plan(plan, samples)
            message = f"{changed} sample(s) got their host from the sheet; {details} got their type or other details."
        else:
            selected = [sample for sample in samples if sample.get("selected")]
            if not selected:
                return no_update, html.Div("Select samples in the table first (the box at the left of each row).", className="mini-note")
            resolution = sheet.resolve_host([bulk_value or ""], dictionary, spine) if (bulk_value or "").strip() else None
            if resolution is None or resolution.status != sheet.OK:
                why = resolution.message if resolution else "Write a species (Genus species) or a code from the dictionary."
                return no_update, html.Div(why, className="mini-note")
            for sample in selected:
                sample["host"] = resolution.species
            changed = len(selected)
            message = f"{changed} selected sample(s) now have {resolution.species} as host."
        return remember_samples(project_data, {**samples_data, "samples": samples}), html.Div(message, className="status-pill")
