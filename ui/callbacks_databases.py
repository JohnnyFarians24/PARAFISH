"""Callbacks related to the databases stage."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from dash import Input, Output, State, dcc, html, no_update
from dash.exceptions import PreventUpdate

from core.config import get_db_paths
from databases.bold_db import BOLDConfig
from core.path_guard import NameRefused, upload_name
from databases.custom_db import CustomDBConfig
from databases.ncbi_db import NCBIConfig
from databases.pr2_db import PR2Config
from databases.reference_filter import resolve_run_marker
from databases.silva_db import SILVAConfig, silva_rank_path
from databases.reference_package import selected_packages
from databases.taxonomy_runner import run_taxonomy_pipeline
from preprocess.cutadapt_runner import resolve_primers
from ui.components.collapsible import details
from ui.components.table import data_table
from ui.pipeline_state import _normalize_store, get_stage_record, stage_ready, stage_status, utc_now_iso
from ui.runtime_state import decode_upload_content, latest_run_dir, resolve_project_data, run_config_from_store, serialize_step_output, slugify


# Plain-language headers: "Best_Identity" is a column name, "% identidade" is what the
# reader is actually looking for.
_CONSENSUS_HEADERS = {
    "feature_id": "ID",
    "ASV_ID": "ID",
    "feature_type": "Type",
    "Best_Identity": "% identity",
    "Best_Coverage": "% coverage",
    "Best_Source": "Source",
    "Reliability": "Reliability",
    "Consensus_Kingdom": "Kingdom",
    "Consensus_Phylum": "Phylum",
    "Consensus_Class": "Class",
    "Consensus_Order": "Order",
    "Consensus_Family": "Family",
    "Consensus_Genus": "Genus",
    "Consensus_Species": "Species",
}



_ID_COLUMNS = ("feature_id", "ASV_ID", "asv_id", "qseqid", "id", "seq_id", "query", "feature")


def _clean_feature_ids(frame):
    """Strip VSEARCH/Illumina cruft from whatever column holds the feature id.

    VSEARCH's ``--relabel_keep`` writes ">OTU1;size=132828 A01426:1215:HW7YLDRX5:..."
    so the centroid read stays traceable — useful, but it means the raw source tables
    show a query id like ``OTU1;size=132828 A01426:...``. "OTU1" is the citable
    identifier; the rest is provenance, and it belongs in otu_id_map.csv, not in a
    column the user is trying to read.
    """
    for column in _ID_COLUMNS:
        if column in frame.columns:
            frame = frame.copy()
            frame[column] = (
                frame[column].astype(str).str.split(";").str[0].str.split().str[0]
            )
            break
    return frame


def _load_hits_frame(db_outputs: dict, run_output_dir, feature_set: str, min_identity: float, min_coverage: float, top_n: int):
    """The ranked hits table, filtered. Returns ``(frame, error)``."""
    import pandas as pd

    from ui.feature_sets import taxonomy_file

    path = taxonomy_file(db_outputs, run_output_dir, feature_set, "taxonomy_hits_csv")
    if not path:
        return None, None
    try:
        frame = pd.read_csv(path)
    except Exception as exc:
        return None, str(exc)
    if frame.empty:
        return frame, None

    for column in ("identity", "coverage", "hit_rank"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")

    if min_identity and "identity" in frame.columns:
        frame = frame[frame["identity"].fillna(-1) >= float(min_identity)]
    if min_coverage and "coverage" in frame.columns:
        # A hit with no coverage (SINTAX) is kept when no coverage floor is asked for,
        # and dropped when one is — it cannot demonstrate it meets the bar.
        frame = frame[frame["coverage"].fillna(-1) >= float(min_coverage)]
    if top_n and "hit_rank" in frame.columns:
        frame = frame[frame["hit_rank"] <= int(top_n)]

    id_col = "feature_id" if "feature_id" in frame.columns else ("ASV_ID" if "ASV_ID" in frame.columns else None)
    if id_col and "reads" in frame.columns:
        # Most-found features first, as the supervisors asked; the hits of a feature stay
        # together and in hit_rank order (reads are the same on all of a feature's rows).
        # Without a read count the order falls back to feature id, as before.
        frame = frame.assign(_reads_sort=pd.to_numeric(frame["reads"], errors="coerce").fillna(-1))
        by = ["_reads_sort", id_col] + (["hit_rank"] if "hit_rank" in frame.columns else [])
        frame = frame.sort_values(by=by, ascending=[False] + [True] * (len(by) - 1), kind="stable")
        frame = frame.drop(columns="_reads_sort")
    else:
        sort_columns = [c for c in ("feature_id", "ASV_ID", "hit_rank") if c in frame.columns]
        if sort_columns:
            frame = frame.sort_values(by=sort_columns)
    return frame, None


# Kept identical to the Setup page's gate and to CustomDBConfig.validate. Three gates
# guarded this one upload and they did not agree: .fna passed Setup and the validator but
# was rejected here, so the same file was accepted or refused depending on which page it
# was dropped on. .fna is what NCBI hands you when you download a nucleotide FASTA.
SUPPORTED_CUSTOM_DB_SUFFIXES = (".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz")


def _is_supported_custom_db_filename(filename: str) -> bool:
    return (filename or "").lower().endswith(SUPPORTED_CUSTOM_DB_SUFFIXES)


def _find_consensus_csv(db_outputs: dict, run_output_dir, feature_set: str = "otu") -> str | None:
    """The consensus table for ONE feature set. Never a blend of both."""
    from ui.feature_sets import taxonomy_file

    resolved = taxonomy_file(db_outputs, run_output_dir, feature_set, "taxonomy_consensus_csv")
    if resolved:
        return resolved
    # Pre-feature-set runs kept a single flat table.
    files = ((db_outputs or {}).get("taxonomy") or {}).get("files") or {}
    value = files.get("taxonomy_consensus_csv")
    if isinstance(value, str) and value and Path(value).exists():
        return value
    return None


def _find_source_status(db_outputs: dict, run_output_dir) -> str | None:
    files = ((db_outputs or {}).get("taxonomy") or {}).get("files") or {}
    value = files.get("source_status_csv")
    if isinstance(value, str) and value and Path(value).exists():
        return value
    if run_output_dir:
        from databases.database_metrics import taxonomy_table_path

        candidate = taxonomy_table_path(Path(run_output_dir) / "databases", "source_status.csv")
        if candidate:
            return str(candidate)
    return None


def _source_status_panel(status_csv: str):
    """Colour-coded per-source status so a crashed DB is never a silent 'None'."""
    import csv

    rows = []
    try:
        with open(status_csv, "r", encoding="utf-8", errors="replace") as handle:
            rows = list(csv.DictReader(handle))
    except Exception:
        return None
    if not rows:
        return None
    palette = {
        "ok": ("#3fb950", "rgba(63,185,80,0.12)", "✓ classified"),
        "no_hits": ("#d29922", "rgba(210,153,34,0.12)", "no assignments"),
        # Neutral, not amber: a source that does not index this marker has not
        # under-performed, and colouring it like "found nothing" invites the reader to
        # conclude the taxa are absent from a database that was never asked.
        "not_applicable": ("#8b98aa", "rgba(139,152,170,0.12)", "incompatible marker"),
        "skipped": ("#8b98aa", "rgba(139,152,170,0.12)", "skipped"),
        "failed": ("#f85149", "rgba(248,81,73,0.12)", "failed"),
    }
    pills = []
    for row in rows:
        status = (row.get("status") or "").strip().lower()
        color, bg, label = palette.get(status, ("#8b98aa", "rgba(139,152,170,0.12)", status or "—"))
        pills.append(
            html.Div(
                [
                    html.Div(row.get("source", ""), style={"fontWeight": "600", "color": "#f4f7fb"}),
                    html.Div(label, style={"color": color, "fontSize": "12px", "fontWeight": "600"}),
                    html.Div(row.get("detail", ""), className="mini-note"),
                ],
                style={"padding": "8px 10px", "borderRadius": "8px", "background": bg, "border": f"1px solid {color}55", "minWidth": "160px", "flex": "1"},
            )
        )
    return html.Div(
        [
            html.Div("Reference databases — status of this run", className="mini-note"),
            html.Div(pills, style={"display": "flex", "flexWrap": "wrap", "gap": "8px"}),
        ]
    )


def _find_custom_besthit(db_outputs: dict, run_output_dir) -> str | None:
    files = ((db_outputs or {}).get("taxonomy") or {}).get("files") or {}
    value = files.get("custom_blast_besthit_csv")
    if isinstance(value, str) and value and Path(value).exists():
        return value
    if run_output_dir:
        candidate = Path(run_output_dir) / "databases" / "custom_blast" / "custom_blast_besthit.csv"
        if candidate.exists():
            return str(candidate)
    return None



_GRAPH_CONFIG = {"displaylogo": False, "responsive": True}


def run_db_classification(*args, **kwargs):
    """Build a compact database summary from shared store data."""
    project_data = resolve_project_data(kwargs.get("project_data") or {})
    samples_data = kwargs.get("samples_data") or {}
    step_outputs = kwargs.get("step_outputs") or {}
    stage_record = get_stage_record(step_outputs, "databases")
    sample_count = len(samples_data.get("samples", []))
    project_name = project_data.get("project_name") or "No project selected"
    status = stage_status(stage_record)
    return html.Div(
        [
            html.Div("Database routing", className="status-pill"),
            html.Div(f"Stage status: {status}", className="status-pill"),
            html.Div(f"Project: {project_name}", className="mini-note"),
            html.Div(f"{sample_count} sample group(s) awaiting taxonomy consensus", className="mini-note"),
        ],
        className="chip-list",
    )


def _source_tables(db_outputs: dict) -> list[tuple[str, str]]:
    """Return ``(label, path)`` for each per-source table the taxonomy stage wrote."""
    files = ((db_outputs or {}).get("taxonomy") or {}).get("files") or {}
    labels = {
        "silva_sintax_csv": "SILVA (SINTAX)",
        "pr2_sintax_csv": "PR2 (SINTAX)",
        "custom_sintax_csv": "Custom DB (SINTAX)",
        "custom_blast_besthit_csv": "Custom DB (BLAST best hit)",
        "blast_tsv": "NCBI (BLAST)",
        "bold_xlsx": "BOLD",
        "conflict_report_csv": "Conflicts between sources",
    }
    found = []
    for key, label in labels.items():
        value = files.get(key)
        if isinstance(value, str) and value and Path(value).exists() and Path(value).stat().st_size > 0:
            found.append((label, value))
    return found


def _read_preview(path: str, max_rows: int = 200):
    """Read a delimited or spreadsheet table into (columns, rows) for preview."""
    import pandas as pd

    suffix = Path(path).suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        frame = pd.read_excel(path, nrows=max_rows)
    else:
        sep = "\t" if suffix in {".tsv", ".txt"} else ","
        # VSEARCH's SINTAX --tabbedout is a headerless TSV written to a .csv name.
        if "sintax" in Path(path).name:
            frame = pd.read_csv(path, sep="\t", header=None, nrows=max_rows)
            frame.columns = ["Query", "Taxonomy (bootstrap)", "Strand", "Taxonomy (above cutoff)"][: len(frame.columns)]
        else:
            frame = pd.read_csv(path, sep=sep, nrows=max_rows)
    return frame


def _resolve_output_dir(run_config_data, project_data=None) -> str | None:
    """The run's output directory, from the session store or reconstructed from disk.

    ``run_config_data`` is per-session: a fresh tab or a restarted app has it empty, so
    ``output_dir`` is gone even though the run is still on disk. Fall back to the project's
    newest run (``latest_run_dir``, which now orders by run_id, not mtime) instead of
    blanking the page — the disk path the Results page already takes. This is Eixo B only:
    it resolves WHICH run, never which feature set.
    """
    output_dir = (run_config_data or {}).get("output_dir")
    if output_dir:
        return str(output_dir)
    run_dir = latest_run_dir(project_data) if project_data else None
    return str(run_dir) if run_dir else None


def _database_metric_paths(db_data, run_config_data, project_data=None) -> dict[str, str]:
    """Locate the taxonomy tables the runner persisted."""
    record = _normalize_store(db_data)
    recorded = record.get("metrics_files") or {}
    paths = {key: value for key, value in recorded.items() if isinstance(value, str) and Path(value).exists()}
    if paths:
        return paths
    output_dir = _resolve_output_dir(run_config_data, project_data)
    if not output_dir:
        return {}
    from databases.database_metrics import database_metrics_paths

    return {key: str(path) for key, path in database_metrics_paths(Path(output_dir) / "databases").items()}


def _taxonomy_file(db_outputs: dict, run_output_dir, key: str, fallback: str) -> str | None:
    """Path to one taxonomy artifact, from the record or its conventional location."""
    files = ((db_outputs or {}).get("taxonomy") or {}).get("files") or {}
    value = files.get(key)
    if isinstance(value, str) and value and Path(value).exists():
        return value
    if run_output_dir:
        from databases.database_metrics import taxonomy_table_path

        candidate = taxonomy_table_path(Path(run_output_dir) / "databases", fallback)
        if candidate:
            return str(candidate)
    return None


def _report_inputs(paths: dict) -> dict | None:
    """Plan 5.3: the files the report by fish is built from, beside the detections."""
    if "detections_csv" not in paths:
        return None
    metrics_dir = Path(paths["detections_csv"]).parent
    return {
        "consensus_csv": str(metrics_dir.parent / "taxonomy_consensus.csv"),
        "detections_csv": paths["detections_csv"],
        "sample_info_csv": paths.get("sample_info_csv") or str(metrics_dir / "sample_info.csv"),
        "host_features_csv": paths.get("host_features_csv") or str(metrics_dir / "host_features.csv"),
        "set_dir": str(metrics_dir.parent),
    }


def _build_report(paths: dict, rank: str, column: str):
    from databases.parasite_report import best_matches, parasite_report

    inputs = _report_inputs(paths)
    if not inputs:
        return None
    return parasite_report(
        inputs["consensus_csv"],
        inputs["detections_csv"],
        inputs["sample_info_csv"],
        inputs["host_features_csv"],
        rank=rank or "family",
        column=column or "host",
        matches=best_matches(inputs["set_dir"]),
    )


def register_callbacks(app: Any) -> None:
    """Register database callbacks in the Dash application."""

    @app.callback(
        Output("report-column", "options"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _report_columns(db_out, run_config_data, project_data):
        import csv

        inputs = _report_inputs(_database_metric_paths(db_out, run_config_data, project_data)) or {}
        names = ["host"]
        info = Path(inputs.get("sample_info_csv") or "")
        if info.is_file():
            with info.open(newline="", encoding="utf-8") as handle:
                header = next(csv.reader(handle), [])
                rows = list(csv.reader(handle))
            for index, name in enumerate(header):
                if name in ("sample_id", "host", "sample_type") or not any(index < len(row) and row[index] for row in rows):
                    continue
                names.append(name)
        return [{"label": name, "value": name} for name in names]

    @app.callback(
        Output("databases-report", "children"),
        Input("store-databases-outputs", "data"),
        Input("report-rank", "value"),
        Input("report-column", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_report(db_out, rank, column, run_config_data, project_data):
        from databases.parasite_report import flat_group_rows

        try:
            report = _build_report(_database_metric_paths(db_out, run_config_data, project_data), rank, column)
        except Exception as exc:
            return html.Div(f"Could not build the table: {exc}", className="empty-state-sub")
        if not report or not report["groups"]:
            return html.Div("No detections outside the host and the controls yet.", className="empty-state-sub")
        header, rows = flat_group_rows(report)
        note = []
        if report["fish_without_individual"]:
            note.append(
                html.Div(
                    f"{report['fish_without_individual']} sample(s) have no individual in the sample sheet and count as a fish each.",
                    className="mini-note",
                )
            )
        return html.Div(
            [
                *note,
                data_table(
                    data=rows,
                    columns=[{"name": name, "id": name} for name in header],
                    sort_action="native",
                    filter_action="native",
                    page_size=15,
                ),
                details(
                    "By fish",
                    data_table(
                        data=report["fish"],
                        columns=[{"name": name, "id": name} for name in report["fish"][0]] if report["fish"] else [],
                        sort_action="native",
                        filter_action="native",
                        page_size=15,
                    ),
                ),
            ]
        )

    @app.callback(
        Output("download-report-xlsx", "data"),
        Input("btn-report-xlsx", "n_clicks"),
        State("report-rank", "value"),
        State("report-column", "value"),
        State("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _download_report(n_clicks, rank, column, db_out, run_config_data, project_data):
        from dash import dcc as dash_dcc

        from databases.parasite_report import report_xlsx

        if not n_clicks:
            raise PreventUpdate
        report = _build_report(_database_metric_paths(db_out, run_config_data, project_data), rank, column)
        if not report or not report["groups"]:
            raise PreventUpdate
        return dash_dcc.send_bytes(report_xlsx(report), f"findings_by_fish_{report['rank']}.xlsx")

    @app.callback(
        Output("databases-feature-set", "options"),
        Output("databases-feature-set", "value"),
        Output("databases-feature-set-note", "children"),
        Input("store-analysis-outputs", "data"),
        State("databases-feature-set", "value"),
        State("store-run-config", "data"),
    )
    def _sync_feature_sets(analysis_out, current, run_config_data):
        """Offer only the feature sets this run actually produced."""
        from ui.feature_sets import available_feature_sets

        analysis = _normalize_store(analysis_out)
        outputs = analysis.get("outputs") or {}
        run_output_dir = (run_config_data or {}).get("output_dir")
        sets = available_feature_sets(outputs, run_output_dir)
        options = [{"label": f" {entry['label']}", "value": entry["key"]} for entry in sets]
        keys = [entry["key"] for entry in sets]
        value = current if current in keys else (keys[0] if keys else "otu")
        if len(keys) > 1:
            note = "This run produced both sets. Switch between them here; to compare them, see the «OTU vs ASV» panel."
        elif keys:
            note = f"This run produced only {sets[0]['label']}. Choose the «both» method on Setup to generate both."
        else:
            note = ""
        return options, value, note

    @app.callback(
        Output("databases-hits", "children"),
        Input("store-databases-outputs", "data"),
        Input("databases-feature-set", "value"),
        Input("hits-min-identity", "value"),
        Input("hits-min-coverage", "value"),
        Input("hits-top-n", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_hits(db_out, feature_set, min_identity, min_coverage, top_n, run_config_data, project_data):
        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        feature_set = feature_set or "otu"

        frame, error = _load_hits_frame(outputs, run_output_dir, feature_set, min_identity or 0, min_coverage or 0, top_n or 0)
        if error:
            return html.Div(f"Hits table unavailable: {error}", className="empty-state-sub")
        if frame is None:
            return html.Div(
                "No hits yet. Run the Databases stage with at least one source that aligns "
                "(NCBI, BOLD or a custom database) — SINTAX does not produce a % identity.",
                className="empty-state-sub",
            )
        if frame.empty:
            return html.Div("No hit passes the chosen filters.", className="empty-state-sub")

        _id_col = "feature_id" if "feature_id" in frame.columns else "ASV_ID"
        n_features = frame[_id_col].nunique() if _id_col in frame.columns else 0
        headers = {**_CONSENSUS_HEADERS, "hit_rank": "Hit #", "identity": "% identity", "coverage": "% coverage", "reliability": "Reliability", "source": "Source", "taxon": "Taxon", "subject": "Reference"}

        # Which database assigned how many features: counted on every hit that passes the
        # identity/coverage filters, not only the top N shown below, so a source whose hits
        # rank 4th or lower is not undercounted.
        from ui.table_export import source_assignment_summary

        all_ranks, _ = _load_hits_frame(outputs, run_output_dir, feature_set, min_identity or 0, min_coverage or 0, 0)
        per_source = source_assignment_summary(all_ranks)
        per_source_block = []
        if not per_source.empty:
            per_source_block = [
                html.Div(
                    "Features per database. \"Named below the domain\" counts the features a database "
                    "placed at least at phylum: SINTAX returns a domain for nearly every feature, so a "
                    "hit alone says little.",
                    className="mini-note",
                ),
                data_table(
                    data=per_source.to_dict("records"),
                    columns=[{"name": str(c), "id": str(c)} for c in per_source.columns],
                    sort_action="native",
                    id="hits-per-source-table",
                    page_size=10,
                ),
            ]

        return html.Div(
            [
                html.Div(
                    [
                        html.Div(f"{len(frame)} hits", className="status-pill"),
                        html.Div(f"{n_features} features", className="status-pill"),
                    ],
                    className="chip-list",
                ),
                *per_source_block,
                data_table(
                    data=frame.to_dict("records"),
                    columns=[{"name": headers.get(str(c), str(c)), "id": str(c)} for c in frame.columns],
                    sort_action="native",
                    filter_action="native",
                    row_selectable="multi",
                    id="hits-table",
                    page_size=15,
                ),
            ],
            style={"display": "flex", "flexDirection": "column", "gap": "10px"},
        )

    @app.callback(
        Output("download-hits-csv", "data"),
        Input("btn-download-hits", "n_clicks"),
        State("store-databases-outputs", "data"),
        State("databases-feature-set", "value"),
        State("hits-min-identity", "value"),
        State("hits-min-coverage", "value"),
        State("hits-top-n", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        State("hits-table-state", "data"),
        prevent_initial_call=True,
    )
    def _download_hits(n_clicks, db_out, feature_set, min_identity, min_coverage, top_n, run_config_data, project_data, table_state=None):
        """Export exactly what the user is looking at, as one flat table.

        Ticked rows only, when any are ticked; otherwise the rows the table's own filter
        leaves; otherwise (nothing ticked, nothing filtered) the whole table as before.
        """
        if not n_clicks:
            raise PreventUpdate
        from ui.table_export import export_positions

        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        feature_set = feature_set or "otu"
        frame, error = _load_hits_frame(outputs, run_output_dir, feature_set, min_identity or 0, min_coverage or 0, top_n or 0)
        if frame is None or error or frame.empty:
            raise PreventUpdate
        positions = export_positions(table_state, len(frame))
        filename = f"{feature_set}_best_hits.csv"
        if positions is not None:
            if not positions:
                raise PreventUpdate
            frame = frame.iloc[positions]
            filename = f"{feature_set}_best_hits_selected.csv"
        return dcc.send_data_frame(frame.to_csv, filename, index=False)

    @app.callback(
        Output("hits-table-state", "data"),
        Input("hits-table", "selected_rows"),
        Input("hits-table", "derived_virtual_indices"),
        State("hits-table", "data"),
    )
    def _remember_hits_view(selected_rows, virtual_indices, data):
        from ui.table_export import table_view_state

        return table_view_state(data, selected_rows, virtual_indices)

    @app.callback(
        Output("feature-summary-table-state", "data"),
        Input("feature-summary-table", "selected_rows"),
        Input("feature-summary-table", "derived_virtual_indices"),
        State("feature-summary-table", "data"),
    )
    def _remember_summary_view(selected_rows, virtual_indices, data):
        from ui.table_export import table_view_state

        return table_view_state(data, selected_rows, virtual_indices)

    @app.callback(
        Output("databases-feature-summary", "children"),
        Input("store-databases-outputs", "data"),
        Input("databases-feature-set", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_feature_summary(db_out, feature_set, run_config_data, project_data):
        """The per-feature deliverable, rendered STRAIGHT from taxonomy_summary.csv.

        No recomputation here: the pipeline wrote the file, this reads it, and the download
        button hands over the same file — one source, two consumers, so the screen and the
        exported table cannot diverge on a reconstructed session.
        """
        import pandas as pd

        from ui.feature_sets import taxonomy_file

        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        feature_set = feature_set or "otu"

        path = taxonomy_file(outputs, run_output_dir, feature_set, "taxonomy_summary_csv")
        if not path:
            return html.Div(
                "No per-feature summary yet. Run the Databases stage with at least one "
                "reference database.",
                className="empty-state-sub",
            )
        try:
            frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        except Exception as exc:
            return html.Div(f"Summary unavailable: {exc}", className="empty-state-sub")
        if frame.empty:
            return html.Div("No feature classified.", className="empty-state-sub")

        headers = {
            "feature_id": "ID",
            "ASV_ID": "ID",
            "feature_type": "Type",
            "consensus_taxon": "Consensus (LCA)",
            "consensus_rank": "Rank",
            "consensus_reliability": "Reliability",
            "align_source": "Alignment — source",
            "align_taxon": "Alignment — taxon",
            "align_identity": "Alignment — % identity",
            "sintax_source": "SINTAX — source",
            "sintax_taxon": "SINTAX — taxon",
            "sintax_confidence": "SINTAX — confidence",
            "sintax_status": "SINTAX — status",
        }

        children = [
            html.Div([html.Div(f"{len(frame)} features", className="status-pill")], className="chip-list"),
            data_table(
                data=frame.to_dict("records"),
                columns=[{"name": headers.get(str(c), str(c)), "id": str(c)} for c in frame.columns],
                sort_action="native",
                filter_action="native",
                row_selectable="multi",
                id="feature-summary-table",
                page_size=15,
            ),
        ]

        # When no feature got a SINTAX call, the three SINTAX columns are empty for the whole
        # table — which reads as a broken tool unless the reason is right here, at the table,
        # not in a panel in another section the reader never connects to it. Caption plus the
        # per-source status inline, so the "why" and the deliverable share one screen. The CSV
        # carries the same answer per row in sintax_status (4f), for the copy the supervisor opens.
        sintax_absent = (
            "sintax_source" not in frame.columns
            or frame["sintax_source"].astype(str).str.strip().eq("").all()
        )
        if sintax_absent:
            children.append(
                html.Div(
                    "The SINTAX columns are empty because no SINTAX source (SILVA/PR2) "
                    "contributed to this run — not because nothing was found. The status of each "
                    "source is below (source_status.csv).",
                    className="empty-state-sub",
                )
            )
            status_csv = _find_source_status(outputs, run_output_dir)
            if status_csv:
                panel = _source_status_panel(status_csv)
                if panel is not None:
                    children.append(panel)

        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "10px"})

    @app.callback(
        Output("download-summary-csv", "data"),
        Input("btn-download-summary", "n_clicks"),
        State("store-databases-outputs", "data"),
        State("databases-feature-set", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        State("feature-summary-table-state", "data"),
        prevent_initial_call=True,
    )
    def _download_summary(n_clicks, db_out, feature_set, run_config_data, project_data, table_state=None):
        """Hand over the exact file the pipeline wrote — not a re-serialization of the screen.

        Unless rows are ticked, or the table is filtered: then only those rows, read from the
        same file the same way the table reads it, with the same columns.
        """
        if not n_clicks:
            raise PreventUpdate
        from ui.feature_sets import taxonomy_file
        from ui.table_export import export_positions

        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        feature_set = feature_set or "otu"
        path = taxonomy_file(outputs, run_output_dir, feature_set, "taxonomy_summary_csv")
        if not path:
            raise PreventUpdate
        if isinstance(table_state, dict) and (table_state.get("selected_rows") or table_state.get("virtual_indices") is not None):
            import pandas as pd

            frame = pd.read_csv(path, dtype=str, keep_default_na=False)
            positions = export_positions(table_state, len(frame))
            if positions is not None:
                if not positions:
                    raise PreventUpdate
                return dcc.send_data_frame(frame.iloc[positions].to_csv, f"{feature_set}_taxonomy_summary_selected.csv", index=False)
        return dcc.send_file(path, filename=f"{feature_set}_taxonomy_summary.csv")

    @app.callback(
        Output("databases-feature-comparison", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_feature_comparison(db_out, run_config_data, project_data):
        import pandas as pd

        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        comparison = outputs.get("feature_set_comparison") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)

        summary_path = comparison.get("feature_set_summary_csv")
        taxa_path = comparison.get("feature_set_taxa_csv")
        if not summary_path and run_output_dir:
            candidate = Path(run_output_dir) / "analysis" / "comparison" / "feature_set_summary.csv"
            summary_path = str(candidate) if candidate.exists() else None
            candidate = Path(run_output_dir) / "analysis" / "comparison" / "feature_set_taxa.csv"
            taxa_path = str(candidate) if candidate.exists() else None

        if not summary_path or not Path(summary_path).exists():
            return html.Div(
                "Available when the run produces both sets. Choose the analysis method "
                "«both» (VSEARCH + DADA2) no Setup.",
                className="empty-state-sub",
            )

        children: list = []
        try:
            summary = pd.read_csv(summary_path)
        except Exception as exc:
            return html.Div(f"Comparison unavailable: {exc}", className="empty-state-sub")

        headers = {
            "feature_set": "Set",
            "label": "Method",
            "n_features": "No. features",
            "n_samples": "No. samples",
            "total_reads": "Reads",
            "features_in_multiple_samples": "In several samples",
            "features_in_one_sample": "In one sample only",
            "mean_reads_per_feature": "Reads/feature",
        }
        children.append(html.Div("Summary — one row per set, never one row holding both", className="mini-note"))
        children.append(
            data_table(
                data=summary.to_dict("records"),
                columns=[{"name": headers.get(str(c), str(c)), "id": str(c)} for c in summary.columns],
            )
        )

        if taxa_path and Path(taxa_path).exists():
            try:
                taxa = pd.read_csv(taxa_path)
            except Exception:
                taxa = None
            if taxa is not None and not taxa.empty:
                both = int((taxa["agreement"] == "both").sum()) if "agreement" in taxa.columns else 0
                otu_only = int((taxa["agreement"] == "otu_only").sum()) if "agreement" in taxa.columns else 0
                asv_only = int((taxa["agreement"] == "asv_only").sum()) if "agreement" in taxa.columns else 0
                taxa_headers = {
                    "taxon": "Taxon",
                    "rank": "Rank",
                    "n_otus": "Nº OTUs",
                    "n_asvs": "Nº ASVs",
                    "otu_reads": "Reads (OTU)",
                    "asv_reads": "Reads (ASV)",
                    "agreement": "Agreement",
                }
                children.append(
                    html.Div(
                        [
                            html.Div(f"{both} taxa detetados pelos dois", className="status-pill"),
                            html.Div(f"{otu_only} by OTUs only", className="status-pill"),
                            html.Div(f"{asv_only} by ASVs only", className="status-pill"),
                        ],
                        className="chip-list",
                        style={"marginTop": "12px"},
                    )
                )
                children.append(
                    html.Div(
                        "Taxon bridge: each side keeps its own feature and read counts, "
                        "in separate columns. They are never summed.",
                        className="mini-note",
                    )
                )
                children.append(
                    data_table(
                        data=taxa.to_dict("records"),
                        columns=[
                            {"name": taxa_headers.get(str(c), str(c)), "id": str(c)}
                            for c in taxa.columns
                            if c not in ("in_otu", "in_asv")
                        ],
                        sort_action="native",
                        filter_action="native",
                        page_size=12,
                        conditional=[
                            {"if": {"filter_query": '{agreement} = "both"', "column_id": "agreement"}, "color": "#3fb950"},
                            {"if": {"filter_query": '{agreement} = "otu_only"', "column_id": "agreement"}, "color": "#d29922"},
                            {"if": {"filter_query": '{agreement} = "asv_only"', "column_id": "agreement"}, "color": "#58a6ff"},
                        ],
                    )
                )

        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "10px"})

    @app.callback(
        Output("databases-resolution", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_resolution(db_out, run_config_data, project_data):
        import pandas as pd

        from ui.plots import taxonomic_resolution_figure, taxonomy_sunburst_figure

        paths = _database_metric_paths(db_out, run_config_data, project_data)
        db = _normalize_store(db_out)
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        children = []

        if "resolution_csv" in paths:
            try:
                resolution = pd.read_csv(paths["resolution_csv"])
            except Exception as exc:
                return html.Div(f"Resolution unavailable: {exc}", className="empty-state-sub")
            figure = taxonomic_resolution_figure(resolution)
            if figure is not None:
                children.append(dcc.Graph(figure=figure, config=_GRAPH_CONFIG))
            children.append(
                data_table(
                    data=resolution.to_dict("records"),
                    columns=[
                        {"name": "Rank", "id": "rank"},
                        {"name": "Features", "id": "n_features", "type": "numeric"},
                        {"name": "% features", "id": "pct_features"},
                        {"name": "Reads", "id": "n_reads", "type": "numeric", "format": {"specifier": ","}},
                        {"name": "% reads", "id": "pct_reads"},
                    ],
                    page_size=9,
                )
            )

        consensus_path = _find_consensus_csv(db.get("outputs") or {}, run_output_dir)
        if consensus_path:
            try:
                sunburst = taxonomy_sunburst_figure(pd.read_csv(consensus_path))
            except Exception:
                sunburst = None
            if sunburst is not None:
                children.append(dcc.Graph(figure=sunburst, config=_GRAPH_CONFIG))

        if not children:
            return html.Div("Run the Databases stage to see taxonomic resolution.", className="empty-state-sub")
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "12px"})

    @app.callback(
        Output("databases-confidence", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_confidence(db_out, run_config_data, project_data):
        import pandas as pd

        from ui.plots import confidence_histogram_figure, reliability_figure

        db = _normalize_store(db_out)
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        assignments_path = _taxonomy_file(db.get("outputs") or {}, run_output_dir, "source_assignments_csv", "source_assignments.csv")
        if not assignments_path:
            return html.Div("Run the Databases stage to see per-assignment confidence.", className="empty-state-sub")
        try:
            assignments = pd.read_csv(assignments_path)
        except Exception as exc:
            return html.Div(f"Assignments unavailable: {exc}", className="empty-state-sub")
        # Deliverables now key on feature_id; a stored run from before the rename still
        # carries ASV_ID, so normalise to the new name before the fixed column spec below.
        if "ASV_ID" in assignments.columns and "feature_id" not in assignments.columns:
            assignments = assignments.rename(columns={"ASV_ID": "feature_id"})
        if assignments.empty:
            return html.Div("No taxonomic assignments were made.", className="empty-state-sub")

        children = []
        for figure in (confidence_histogram_figure(assignments), reliability_figure(assignments)):
            if figure is not None:
                children.append(dcc.Graph(figure=figure, config=_GRAPH_CONFIG))

        red, amber, green = "#f85149", "#d29922", "#3fb950"
        children.append(
            data_table(
                data=assignments.to_dict("records"),
                columns=[
                    {"name": "OTU / ASV", "id": "feature_id"},
                    {"name": "Source", "id": "source"},
                    {"name": "Deepest rank", "id": "rank"},
                    {"name": "Taxon", "id": "taxon"},
                    {"name": "% identity", "id": "identity"},
                    {"name": "% coverage", "id": "coverage"},
                    {"name": "Confidence", "id": "confidence"},
                    {"name": "Reliability", "id": "reliability"},
                ],
                sort_action="native",
                filter_action="native",
                page_size=12,
                conditional=[
                    {"if": {"filter_query": '{reliability} = "low"', "column_id": "reliability"}, "color": red, "fontWeight": "600"},
                    {"if": {"filter_query": '{reliability} = "moderate"', "column_id": "reliability"}, "color": amber, "fontWeight": "600"},
                    {"if": {"filter_query": '{reliability} = "high"', "column_id": "reliability"}, "color": green, "fontWeight": "600"},
                ],
            )
        )
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "12px"})

    @app.callback(
        Output("databases-conflicts", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_conflicts(db_out, run_config_data, project_data):
        import pandas as pd

        db = _normalize_store(db_out)
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        path = _taxonomy_file(db.get("outputs") or {}, run_output_dir, "conflict_report_csv", "conflict_report.csv")
        if not path:
            return html.Div("Run the Databases stage to compare sources.", className="empty-state-sub")
        try:
            conflicts = pd.read_csv(path)
        except Exception as exc:
            return html.Div(f"Conflict report unavailable: {exc}", className="empty-state-sub")
        if conflicts.empty:
            return html.Div(
                "No conflicts: every OTU/ASV classified by more than one source got the same answer at every rank.",
                className="mini-note",
                style={"color": "var(--green)"},
            )
        return html.Div(
            [
                html.Div(
                    f"{len(conflicts)} OTU/ASV(s) where the sources disagree. The consensus falls back to the "
                    "deepest rank they do agree on.",
                    className="mini-note",
                ),
                data_table(
                    data=conflicts.to_dict("records"),
                    columns=[{"name": str(column), "id": str(column)} for column in conflicts.columns],
                    sort_action="native",
                    filter_action="native",
                    page_size=12,
                ),
            ]
        )

    @app.callback(
        Output("databases-contaminants", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_contaminants(db_out, run_config_data, project_data):
        import pandas as pd

        from ui.plots import contaminant_figure

        paths = _database_metric_paths(db_out, run_config_data, project_data)
        if "contaminants_csv" not in paths:
            return html.Div(
                "No blanks were marked. Set the Type of the blank samples (field, extraction or PCR blank) in "
                "the Samples table to screen for reagent and cross contamination.",
                className="empty-state-sub",
            )
        try:
            contaminants = pd.read_csv(paths["contaminants_csv"])
        except Exception as exc:
            return html.Div(f"Contamination screen unavailable: {exc}", className="empty-state-sub")

        n_flagged = int(contaminants["is_contaminant"].sum())
        children = [
            html.Div(
                [
                    html.Div(f"{n_flagged} feature(s) flagged as contaminants", className="status-pill"),
                    html.Div(f"{len(contaminants)} feature(s) screened", className="status-pill"),
                ],
                className="chip-list",
            ),
            html.Div(
                "decontam's prevalence method: a feature that turns up in the blanks and few real samples is "
                "contamination however abundant it is, and is not counted as a detection (detections.csv). Positive "
                "controls take no part. With only a couple of blanks the test has little power, so an unflagged "
                "feature is not evidence of cleanliness.",
                className="mini-note",
            ),
        ]
        figure = contaminant_figure(contaminants)
        if figure is not None:
            children.append(dcc.Graph(figure=figure, config=_GRAPH_CONFIG))
        children.append(
            data_table(
                data=contaminants.head(200).to_dict("records"),
                columns=[
                    {"name": "Feature", "id": "feature"},
                    {"name": "Prev. controls", "id": "prevalence_controls"},
                    {"name": "Prev. samples", "id": "prevalence_samples"},
                    {"name": "Reads (controls)", "id": "reads_controls", "type": "numeric"},
                    {"name": "Reads (samples)", "id": "reads_samples", "type": "numeric"},
                    {"name": "Score", "id": "score"},
                    {"name": "Test", "id": "test"},
                    {"name": "Contaminant", "id": "is_contaminant"},
                ],
                sort_action="native",
                page_size=12,
                conditional=[
                    {"if": {"filter_query": "{is_contaminant} = 1"}, "backgroundColor": "rgba(248,81,73,0.10)"},
                ],
            )
        )
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "10px"})

    @app.callback(
        Output("databases-prevalence", "children"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_prevalence(db_out, run_config_data, project_data):
        import pandas as pd

        from ui.plots import prevalence_figure

        paths = _database_metric_paths(db_out, run_config_data, project_data)
        if "taxon_prevalence_csv" not in paths:
            return html.Div("Run the Databases stage to see per-taxon prevalence.", className="empty-state-sub")
        try:
            prevalence = pd.read_csv(paths["taxon_prevalence_csv"])
        except Exception as exc:
            return html.Div(f"Prevalence unavailable: {exc}", className="empty-state-sub")

        children = []
        if "permanova_csv" in paths:
            try:
                result = pd.read_csv(paths["permanova_csv"]).iloc[0]
                # Runs written before the seed was recorded have no such column.
                seed = f", seed {int(result['seed'])}" if "seed" in result and pd.notna(result["seed"]) else ""
                children.append(
                    html.Div(
                        f"{result['test']}: pseudo-F = {result['pseudo_f']}, p = {result['p_value']} "
                        f"({int(result['n_groups'])} groups, {int(result['n_samples'])} samples, "
                        f"{int(result['permutations'])} permutations{seed}).",
                        className="status-pill",
                    )
                )
            except Exception:
                pass
        figure = prevalence_figure(prevalence)
        if figure is not None:
            children.append(dcc.Graph(figure=figure, config=_GRAPH_CONFIG))
        children.append(
            data_table(
                data=prevalence.to_dict("records"),
                columns=[
                    {"name": "Taxon", "id": "taxon"},
                    {"name": "Detected in", "id": "n_detected", "type": "numeric"},
                    {"name": "Samples", "id": "n_samples", "type": "numeric"},
                    {"name": "Prevalence", "id": "prevalence"},
                    {"name": "95% CI low", "id": "ci_low"},
                    {"name": "95% CI high", "id": "ci_high"},
                    {"name": "Total reads", "id": "total_reads", "type": "numeric", "format": {"specifier": ","}},
                ],
                sort_action="native",
                filter_action="native",
                page_size=15,
            )
        )
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "10px"})

    @app.callback(
        Output("databases-summary", "children", allow_duplicate=True),
        Input("store-databases-outputs", "data"),
        State("store-project", "data"),
        State("store-samples", "data"),
        State("store-analysis-outputs", "data"),
        prevent_initial_call="initial_duplicate",
    )
    def _sync_databases_summary(db_out, project_data, samples_data, analysis_out):
        return run_db_classification(
            project_data=project_data,
            samples_data=samples_data,
            step_outputs={"analysis": _normalize_store(analysis_out), "databases": _normalize_store(db_out)},
        )

    @app.callback(
        Output("databases-consensus", "children"),
        Input("store-databases-outputs", "data"),
        Input("databases-feature-set", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_consensus(db_out, feature_set, run_config_data, project_data):
        from ui.feature_sets import FEATURE_SET_NOUN

        db = _normalize_store(db_out)
        outputs = db.get("outputs") or {}
        run_output_dir = _resolve_output_dir(run_config_data, project_data)
        feature_set = feature_set or "otu"
        noun = FEATURE_SET_NOUN.get(feature_set, "feature")

        children: list = []
        consensus_path = _find_consensus_csv(outputs, run_output_dir, feature_set)
        if not consensus_path:
            children.append(
                html.Div(
                    f"No taxonomy consensus for {noun}s yet. Enable at least one reference "
                    f"database and run the Databases stage (and the analysis method that produces {noun}s).",
                    className="empty-state-sub",
                )
            )
        else:
            try:
                frame = _read_preview(consensus_path, max_rows=500)
            except Exception as exc:
                children.append(html.Div(f"Consensus table unavailable: {exc}", className="empty-state-sub"))
            else:
                from databases.database_metrics import count_to_genus_or_deeper

                # Same rule as the "Taxonomic resolution" table below: the deepest rank
                # the consensus reached. Counting non-empty genus cells disagreed with it.
                classified = count_to_genus_or_deeper(frame.fillna("").astype(str).to_dict("records"))
                pills = [
                    html.Div(f"{len(frame)} {noun}s", className="status-pill"),
                    html.Div(f"{classified} classified to genus or species", className="status-pill"),
                ]
                if "Reliability" in frame.columns:
                    high = int((frame["Reliability"].astype(str) == "high").sum())
                    pills.append(html.Div(f"{high} high reliability", className="status-pill"))
                children.append(html.Div(pills, className="chip-list"))

                # Sort by the evidence, best first, so the strongest calls are the ones
                # you see without scrolling.
                if "Best_Identity" in frame.columns:
                    frame = frame.sort_values(
                        by=[c for c in ("Best_Identity", "Best_Coverage") if c in frame.columns],
                        ascending=False,
                        na_position="last",
                    )
                children.append(
                    data_table(
                        data=frame.to_dict("records"),
                        columns=[{"name": _CONSENSUS_HEADERS.get(str(c), str(c)), "id": str(c)} for c in frame.columns],
                        sort_action="native",
                        filter_action="native",
                        page_size=12,
                    )
                )

        sources = _source_tables(outputs)
        if sources:
            # These are the RAW per-source dumps, straight from BLAST/SINTAX/BOLD. They
            # still carry unprocessed Illumina headers in the query column
            # ("OTU1;size=132828 A01426:1215:HW7YLDRX5:..."), which is an internal
            # artefact and not something to show a user by default. Tabs are right here
            # (the sources are mutually exclusive views of the same features), but the
            # whole block belongs behind a disclosure until the ids are clean.
            tabs = []
            for label, path in sources:
                try:
                    frame = _read_preview(path)
                except Exception as exc:
                    body = html.Div(f"Could not read {Path(path).name}: {exc}", className="empty-state-sub")
                else:
                    frame = _clean_feature_ids(frame)
                    body = data_table(
                        data=frame.to_dict("records"),
                        columns=[{"name": str(c), "id": str(c)} for c in frame.columns],
                        sort_action="native",
                        page_size=10,
                    )
                tabs.append(dcc.Tab(label=label, children=html.Div(body, style={"paddingTop": "10px"})))
            children.append(
                details(
                    "Per-source results (raw data)",
                    dcc.Tabs(tabs),
                    subtitle="raw output from each database — for auditing",
                )
            )

        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "10px"})

    @app.callback(
        Output("databases-visuals", "children"),
        Input("store-databases-outputs", "data"),
        Input("store-analysis-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_db_visuals(db_out, analysis_out, run_config_data, project_data):
        from analysis.community_analysis import bray_curtis_matrix, pcoa, sample_summary, taxa_composition
        from ui.callbacks_results import _find_abundance_matrix
        from ui.plots import beta_heatmap_figure, composition_figure, ordination_figure

        db = _normalize_store(db_out)
        analysis = _normalize_store(analysis_out)
        run_output_dir = _resolve_output_dir(run_config_data, project_data)

        graph_config = {"displaylogo": False, "responsive": True}
        children: list = []

        # Per-source status first, so a crashed/skipped reference DB is explicit.
        status_csv = _find_source_status(db.get("outputs") or {}, run_output_dir)
        if status_csv:
            panel = _source_status_panel(status_csv)
            if panel is not None:
                children.append(panel)

        matrix_path = _find_abundance_matrix(analysis.get("outputs") or {}, run_output_dir)
        if not matrix_path:
            if children:
                children.append(html.Div("Run the analysis and databases stages to see taxonomic composition and sample comparison.", className="empty-state-sub"))
                return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "14px"})
            return html.Div("Run the analysis and databases stages to see taxonomic composition and sample comparison.", className="empty-state-sub")
        consensus_path = _find_consensus_csv(db.get("outputs") or {}, run_output_dir)

        comp_fig = composition_figure(taxa_composition(matrix_path, consensus_path, rank="genus", top_n=12))
        if comp_fig is not None:
            children.append(dcc.Graph(figure=comp_fig, config=graph_config))

        bc = bray_curtis_matrix(matrix_path)
        ord_fig = ordination_figure(pcoa(bc))
        if ord_fig is not None:
            children.append(dcc.Graph(figure=ord_fig, config=graph_config))
        beta_fig = beta_heatmap_figure(bc)
        if beta_fig is not None:
            children.append(dcc.Graph(figure=beta_fig, config=graph_config))

        summary = sample_summary(matrix_path, consensus_path, rank="genus")
        if summary:
            summary_sorted = sorted(summary, key=lambda s: s["reads"], reverse=True)
            children.append(
                html.Div(
                    [
                        html.Div("Per-sample summary — sortable to find the best/worst samples", className="mini-note"),
                        data_table(
                            data=summary_sorted,
                            columns=[{"name": c, "id": c} for c in ("sample", "reads", "richness", "shannon", "pct_classified")],
                            sort_action="native",
                            page_size=15,
                        ),
                    ]
                )
            )

        if not children:
            return html.Div("Not enough data for taxonomic comparison yet.", className="empty-state-sub")
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "14px"})

    @app.callback(
        Output("custom-comparison", "children"),
        Input("store-databases-outputs", "data"),
        Input("custom-cmp-minid", "value"),
        Input("custom-cmp-species", "value"),
        State("store-analysis-outputs", "data"),
        State("store-run-config", "data"),
    )
    def _render_custom_comparison(db_out, min_id, species_filter, analysis_out, run_config_data):
        from analysis.custom_db_compare import build_custom_comparison
        from ui.callbacks_results import _find_abundance_matrix
        from ui.plots import detection_heatmap_figure, match_rate_figure

        db = _normalize_store(db_out)
        analysis = _normalize_store(analysis_out)
        run_output_dir = (run_config_data or {}).get("output_dir")
        besthit = _find_custom_besthit(db.get("outputs") or {}, run_output_dir)
        if not besthit:
            return html.Div(
                "No custom-database comparison yet. Upload a reference FASTA above, then run the Databases stage.",
                className="empty-state-sub",
            )
        matrix_path = _find_abundance_matrix(analysis.get("outputs") or {}, run_output_dir)
        if not matrix_path:
            return html.Div("Run the analysis stage first to build the abundance matrix.", className="empty-state-sub")
        consensus_path = _find_consensus_csv(db.get("outputs") or {}, run_output_dir)

        comp = build_custom_comparison(
            besthit,
            matrix_path,
            min_identity=float(min_id or 0),
            species_filter=(species_filter or None),
            consensus_csv=consensus_path,
        )
        if comp.get("error"):
            return html.Div(comp["error"], className="empty-state-sub")

        summary = comp.get("summary") or {}
        graph_config = {"displaylogo": False, "responsive": True}
        children: list = []

        chips = html.Div(
            [
                html.Div(f"{summary.get('n_otus', 0)} OTUs/ASVs", className="status-pill"),
                html.Div(f"{summary.get('n_matched', 0)} matched", className="status-pill"),
                html.Div(f"{summary.get('n_unmatched', 0)} None (no match)", className="status-pill"),
                html.Div(f"{summary.get('pct_matched', 0)}% matched", className="status-pill"),
                html.Div(f"{summary.get('n_taxa', 0)} taxa · {summary.get('n_samples', 0)} samples", className="status-pill"),
            ],
            className="chip-list",
        )
        children.append(chips)

        donut = match_rate_figure(summary)
        if donut is not None:
            children.append(dcc.Graph(figure=donut, config=graph_config))
        heat = detection_heatmap_figure(comp.get("detection") or {})
        if heat is not None:
            children.append(dcc.Graph(figure=heat, config=graph_config))

        per_otu = comp.get("per_otu") or []
        max_rows = 1000
        truncated = len(per_otu) > max_rows
        table_rows = per_otu[:max_rows]
        columns = [
            {"name": "OTU / ASV", "id": "OTU_ID"},
            {"name": "Custom DB match", "id": "species"},
            {"name": "Public DBs (consensus)", "id": "public_species"},
            {"name": "% identity", "id": "pident"},
            {"name": "Total reads", "id": "total_reads"},
            {"name": "# samples", "id": "n_samples_detected"},
            {"name": "Status", "id": "status"},
        ]
        red = "#f85149"
        style_conditional = [
            {"if": {"filter_query": '{status} = "None"'}, "backgroundColor": "rgba(248,81,73,0.10)"},
            {"if": {"filter_query": '{species} = "None"', "column_id": "species"}, "color": red, "fontWeight": "600"},
            {"if": {"filter_query": '{public_species} = "None"', "column_id": "public_species"}, "color": red, "fontWeight": "600"},
            {"if": {"filter_query": '{status} = "None"', "column_id": "status"}, "color": red, "fontWeight": "600"},
            {"if": {"filter_query": '{status} = "Match"', "column_id": "status"}, "color": "#3fb950", "fontWeight": "600"},
        ]
        children.append(
            html.Div(
                [
                    html.Div(
                        "Per-OTU comparison — Custom DB match vs public-database consensus. 'None' (red) = no match. "
                        + (f"Showing top {max_rows} of {len(per_otu)} OTUs by reads." if truncated else "Sortable and filterable."),
                        className="mini-note",
                    ),
                    data_table(
                        data=table_rows,
                        columns=columns,
                        sort_action="native",
                        filter_action="native",
                        page_size=15,
                        conditional=style_conditional,
                    ),
                ]
            )
        )
        return html.Div(children, style={"display": "flex", "flexDirection": "column", "gap": "14px"})

    @app.callback(
        Output("custom-db-upload-status", "children"),
        Output("store-run-config", "data", allow_duplicate=True),
        Input("upload-custom-db", "contents"),
        State("upload-custom-db", "filename"),
        State("store-project", "data"),
        State("store-run-config", "data"),
        prevent_initial_call=True,
    )
    def _handle_custom_db_upload(contents, filename, project_data, run_config_data):
        if not contents or not filename:
            raise PreventUpdate
        if not _is_supported_custom_db_filename(filename):
            return html.Div(f"Unsupported format: {filename}. Use .fasta, .fa or .fasta.gz", style={"color": "red"}), no_update
        project = resolve_project_data(project_data)
        project_name = project.get("project_name") or "project"
        from core.project_store import projects_root

        try:
            name = upload_name(filename)
        except NameRefused as exc:
            return html.Div(str(exc), style={"color": "red"}), no_update
        db_dir = projects_root() / slugify(project_name) / "custom_dbs"
        db_dir.mkdir(parents=True, exist_ok=True)
        dest = db_dir / name
        dest.write_bytes(decode_upload_content(contents))
        config = CustomDBConfig(dest)
        valid, error = config.validate()
        if not valid:
            dest.unlink(missing_ok=True)
            return html.Div(f"Invalid file: {error}", style={"color": "red"}), no_update
        raw = dict(run_config_data or {})
        params = raw.setdefault("vsearch_params", {})
        params["custom_db_path"] = str(dest)
        params["custom_db_kind"] = config.kind
        if config.kind == "blast":
            mode_note = "BLAST (blastn) comparison against the OTUs/ASVs"
        else:
            mode_note = "SINTAX classification (headers with ;tax=) folded into the consensus"
        return (
            html.Div(
                [
                    html.Div(f"✓ Carregada: {filename}", style={"color": "#3fb950", "fontWeight": "600"}),
                    html.Div(f"Modo detetado: {mode_note}.", className="mini-note"),
                    html.Div("Run the Databases stage to compare the samples against this database.", className="mini-note"),
                ]
            ),
            raw,
        )

    @app.callback(
        Output("databases-summary", "children"),
        Output("store-databases-outputs", "data"),
        Input("btn-run-databases", "n_clicks"),
        State("store-project", "data"),
        State("store-run-config", "data"),
        State("store-samples", "data"),
        State("store-analysis-outputs", "data"),
        State("store-databases-outputs", "data"),
        prevent_initial_call=True,
    )
    def _run_databases(n_clicks, project_data, run_config_data, samples_data, analysis_outputs, databases_outputs):
        if not n_clicks:
            raise PreventUpdate
        run_config = run_config_from_store(project_data, samples_data, run_config_data)
        analysis_record = _normalize_store(analysis_outputs)
        existing = _normalize_store(databases_outputs)
        signature = "|".join([run_config.run_id, run_config.branch.value, analysis_record.get("signature", "")])

        if existing.get("signature") == signature and stage_status(existing) in {"success", "failure", "blocked"}:
            return run_db_classification(project_data=project_data, samples_data=samples_data, step_outputs={"analysis": analysis_record, "databases": existing}), no_update

        if not stage_ready(analysis_record):
            record = {
                "signature": signature,
                "status": "blocked" if stage_status(analysis_record) == "failure" else "pending",
                "updated_at": utc_now_iso(),
                "outputs": {},
                "log_lines": [{"ts": utc_now_iso(), "level": "ERR" if stage_status(analysis_record) == "failure" else "INF", "msg": "Taxonomy waiting for the analysis to complete"}],
                "blocked_by": "analysis" if stage_status(analysis_record) == "failure" else None,
            }
            return run_db_classification(project_data=project_data, samples_data=samples_data, step_outputs={"analysis": analysis_record, "databases": record}), record

        combined_fasta_value = (analysis_record.get("outputs") or {}).get("combined_fasta")
        if not combined_fasta_value:
            record = {
                "signature": signature,
                "status": "failure",
                "updated_at": utc_now_iso(),
                "outputs": {},
                "log_lines": [{"ts": utc_now_iso(), "level": "ERR", "msg": "The analysis produced no combined FASTA"}],
                "error_message": "The analysis produced no combined FASTA",
            }
            return run_db_classification(project_data=project_data, samples_data=samples_data, step_outputs={"analysis": analysis_record, "databases": record}), record

        fasta_path = Path(combined_fasta_value)
        if not fasta_path.exists():
            record = {
                "signature": signature,
                "status": "failure",
                "updated_at": utc_now_iso(),
                "outputs": {},
                "log_lines": [{"ts": utc_now_iso(), "level": "ERR", "msg": f"Combined FASTA not found: {fasta_path}"}],
                "error_message": f"Combined FASTA not found: {fasta_path}",
            }
            return run_db_classification(project_data=project_data, samples_data=samples_data, step_outputs={"analysis": analysis_record, "databases": record}), record
        db_paths = get_db_paths()
        custom_db_raw = (run_config.vsearch_params or {}).get("custom_db_path")
        custom_db_path = Path(custom_db_raw) if custom_db_raw and Path(custom_db_raw).exists() else None
        custom_db_kind = (run_config.vsearch_params or {}).get("custom_db_kind")
        from ui.callbacks_results import _find_abundance_matrix

        abundance_matrix_path = _find_abundance_matrix(analysis_record.get("outputs") or {}, run_config.output_dir)
        sintax_cutoff = float(run_config.vsearch_params.get("sintax_cutoff", 0.8))
        db_sources = set(
            (run_config_data or {}).get("db_sources")
            or (run_config_data or {}).get("vsearch_params", {}).get("db_sources")
            or []
        )
       
        silva_ranks, _silva_ranks_note = silva_rank_path(db_paths)
        silva_config = SILVAConfig(db_path=db_paths.silva, rank_path=silva_ranks) if "silva" in db_sources and db_paths.silva and db_paths.silva.exists() else None
        pr2_config = PR2Config(db_path=db_paths.pr2, tax_path=db_paths.pr2_tax) if "pr2" in db_sources and db_paths.pr2 and db_paths.pr2.exists() else None
        # BOLDigger3 works against the remote BOLD API, so it must NOT be gated on
        # a local directory existing — only on the user enabling the BOLD source.
        # ``run_boldigger`` surfaces a clear message if credentials/tool are absent.
        bold_config = (
            BOLDConfig(
                db_path=db_paths.bold_dir or Path("databases/bold"),
                db_source=int(run_config.bold_params.get("db", 1)),
                mode=int(run_config.bold_params.get("mode", 2)),
            )
            if "bold" in db_sources
            else None
        )
        ncbi_config = (
            NCBIConfig(
                local_db_path=db_paths.blast,
                use_remote=not (db_paths.blast and db_paths.blast.exists()),
                evalue=float(run_config.vsearch_params.get("ncbi_evalue", 1e-10)),
                max_target_seqs=int(run_config.vsearch_params.get("ncbi_maxhits", 5)),
            )
            if "ncbi" in db_sources
            else None
        )

        log_lines = [{"ts": utc_now_iso(), "level": "RUN", "msg": "Starting taxonomy pipeline"}]
        run_marker, marker_note = resolve_run_marker(
            (sample.marker for sample in run_config.samples), run_config.vsearch_params
        )
        log_lines.append({"ts": utc_now_iso(), "level": "INFO", "msg": f"Run marker: {run_marker or 'not identified'}"})
        if marker_note:
            log_lines.append({"ts": utc_now_iso(), "level": "WARN", "msg": marker_note})
        taxonomy_result = run_taxonomy_pipeline(
			fasta_path,
			run_config.output_dir / "databases",
			silva_config=silva_config,
			pr2_config=pr2_config,
			ncbi_config=ncbi_config,
			bold_config=bold_config,
            custom_db_path=custom_db_path,
            custom_db_kind=custom_db_kind,
            abundance_matrix_path=Path(abundance_matrix_path) if abundance_matrix_path else None,
            sintax_cutoff=sintax_cutoff,
            consensus_method=str(run_config.vsearch_params.get("db_consensus") or "lca"),
            threads=int(run_config.vsearch_params.get("threads", 8)),
            # Cut SILVA/PR2 to the region this run amplified: it is what lets them run
            # locally at all on a small machine, and it matches reference to query.
            marker=run_marker,
            primers=resolve_primers(run_config),
            identity_floor=run_config.vsearch_params.get("identity_floor"),
            taxdump_path=getattr(get_db_paths(), "taxdump", None),
            reference_packages=selected_packages(db_sources, getattr(get_db_paths(), "packages", ())),
		)
        log_lines.append({"ts": utc_now_iso(), "level": "OK" if taxonomy_result.success else "ERR", "msg": taxonomy_result.error_message or "Taxonomy pipeline completed"})
        try:
            from databases.database_metrics import build_database_metrics
            from core.models import control_sample_ids, negative_control_ids
            from databases.host import declared_hosts

            metrics_files = {
                key: str(path)
                for key, path in build_database_metrics(
                    run_config.output_dir / "databases",
                    taxonomy_result.files.get("taxonomy_consensus_csv"),
                    abundance_matrix_path,
                    control_samples=control_sample_ids(run_config.samples),
                    negative_samples=negative_control_ids(run_config.samples),
                    contaminant_threshold=run_config.vsearch_params.get("contaminant_threshold"),
                    sample_types={sample.internal_id: sample.sample_type for sample in run_config.samples},
                    sample_metadata={sample.internal_id: sample.metadata for sample in run_config.samples},
                    groups={sample.internal_id: sample.group for sample in run_config.samples if sample.group},
                    detection_min_reads=run_config.vsearch_params.get("detection_min_reads"),
                    detection_min_relative_abundance=run_config.vsearch_params.get("detection_min_relative_abundance"),
                    hosts=declared_hosts(run_config.samples),
                    host_fasta=run_config.vsearch_params.get("host_sequences"),
                    features_fasta=fasta_path,
                    taxdump_path=getattr(get_db_paths(), "taxdump", None),
                    threads=int(run_config.vsearch_params.get("threads", 8)),
                ).items()
            }
        except Exception as exc:
            metrics_files = {}
            log_lines.append({"ts": utc_now_iso(), "level": "ERR", "msg": f"Failed to build taxonomy metrics: {exc}"})

        record = {
            "signature": signature,
            "status": "success" if taxonomy_result.success else "failure",
            "updated_at": utc_now_iso(),
            "outputs": {"taxonomy": serialize_step_output(taxonomy_result)},
            "metrics_files": metrics_files,
            "log_lines": log_lines,
            "error_message": taxonomy_result.error_message,
        }
        return run_db_classification(project_data=project_data, samples_data=samples_data, step_outputs={"analysis": analysis_record, "databases": record}), record
