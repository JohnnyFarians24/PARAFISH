"""Results-page summary callbacks: run header, read funnel, stage cards, exports.

Everything here reads the run from disk (core.run_registry), not from the session
stores, so Results is meaningful after a restart or on a fresh tab.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Optional

from dash import Input, Output, State, ctx, dcc, html, no_update
from dash.exceptions import PreventUpdate

from ui.components.cards import empty_state, kpi, status_badge
from ui.components.failures import failures_panel
from ui.components.table import data_table

_GRAPH_CONFIG = {"displaylogo": False, "responsive": True}


def _state(run_config_data, project_data):
    from core.run_registry import load_run_state, run_dir_for

    run_dir = run_dir_for(run_config_data, project_data)
    return run_dir, load_run_state(run_dir)


def _read_csv(path):
    import pandas as pd

    try:
        return pd.read_csv(path)
    except Exception:
        return None


def _metric_paths(state: dict, stage: str) -> dict:
    from core.run_registry import stage_record

    files = stage_record(state, stage).get("metrics_files") or {}
    return {key: value for key, value in files.items() if isinstance(value, str) and Path(value).exists()}


def register_callbacks(app: Any) -> None:

    # ── Bloco A — run header ─────────────────────────────────────────────
    @app.callback(
        Output("results-run-header", "children"),
        Input("store-run-config", "data"),
        Input("store-databases-outputs", "data"),
        State("store-project", "data"),
    )
    def _render_header(run_config_data, _db, project_data):
        from core.run_registry import overall_status, run_stages

        run_dir, state = _state(run_config_data, project_data)
        if not state:
            return empty_state("No run found.", hint="Run the pipeline from «Set up your run».")

        overall = overall_status(state)
        stages = run_stages(state)
        run_id = state.get("run_id") or (run_dir.name if run_dir else "—")
        project = run_dir.parent.name if run_dir else "—"
        db_sources = (run_config_data or {}).get("db_sources") or []

        chips = [
            html.Div(f"Project: {project}", className="status-pill"),
            html.Div(f"Run: {run_id}", className="status-pill"),
            html.Div(f"Databases: {', '.join(db_sources).upper() or 'none'}", className="status-pill"),
        ]
        # Plan 3.2: which stages this run did not make itself, and which run did.
        for origin in dict.fromkeys((state.get("reused") or {}).values()):
            names = ", ".join(stage for stage, run in state["reused"].items() if run == origin)
            chips.append(html.Div(f"Taken from run {origin}: {names}", className="status-pill"))
        summary = " · ".join(f"{s['label']} {s['status']}" for s in stages)
        return html.Div(
            [
                html.Div(
                    [
                        html.Div("Run status", className="card-title", style={"marginBottom": "0"}),
                        status_badge(overall),
                    ],
                    style={"display": "flex", "alignItems": "center", "gap": "12px"},
                ),
                html.Div(chips, className="chip-list", style={"marginTop": "8px"}),
                html.Div(summary, className="mini-note"),
                failures_panel(state, run_dir),
            ]
        )

    # ── Bloco B — read funnel ────────────────────────────────────────────
    @app.callback(
        Output("results-funnel", "children"),
        Input("store-run-config", "data"),
        Input("store-databases-outputs", "data"),
        State("store-project", "data"),
    )
    def _render_funnel(run_config_data, _db, project_data):
        from ui.plots import read_funnel_figure

        run_dir, state = _state(run_config_data, project_data)
        if not state:
            return empty_state("No run.")

        steps = _funnel_steps(run_dir, state)
        if not steps:
            return empty_state("Not enough tracking data to build the funnel.")
        return dcc.Graph(figure=read_funnel_figure(steps), config=_GRAPH_CONFIG)

    # ── Bloco C — per-stage KPI cards ────────────────────────────────────
    @app.callback(
        Output("results-stage-cards", "children"),
        Input("store-run-config", "data"),
        Input("store-databases-outputs", "data"),
        State("store-project", "data"),
    )
    def _render_stage_cards(run_config_data, _db, project_data):
        from core.run_registry import run_stages

        run_dir, state = _state(run_config_data, project_data)
        if not state:
            return empty_state("No run.")

        by_key = {stage["key"]: stage for stage in run_stages(state)}
        cards = []

        for key, href, builder in (
            ("qc", "/qc", _qc_card),
            ("preprocess", "/preprocess", _preprocess_card),
            ("analysis", "/analysis", _analysis_card),
            ("databases", "/databases", _databases_card),
            ("phylo", "/phylo", _phylo_card),
        ):
            stage = by_key.get(key, {})
            status = stage.get("status", "pending")
            if status in ("skipped", "pending") or not stage.get("has_outputs"):
                # A stage that did not run says so. Never a blank card.
                cards.append(
                    html.Div(
                        [
                            html.Div("—", className="stat-value", style={"color": "#8b98aa"}),
                            html.Div(stage.get("label", key), className="stat-label"),
                            html.Div(status_badge(status), style={"marginTop": "4px"}),
                        ],
                        className="stat-card",
                    )
                )
                continue
            cards.append(builder(run_dir, state, href, status))

        return html.Div(cards, className="grid-5" if len(cards) == 5 else "grid-3")

    # ── Bloco D — composition ────────────────────────────────────────────
    @app.callback(
        Output("results-composition", "children"),
        Input("results-composition-rank", "value"),
        Input("results-composition-exclude", "value"),
        Input("store-databases-outputs", "data"),
        State("store-run-config", "data"),
        State("store-project", "data"),
    )
    def _render_composition(rank, exclude, _db, run_config_data, project_data):
        from ui.plots import stacked_composition_figure

        run_dir, state = _state(run_config_data, project_data)
        if not run_dir:
            return empty_state("No run.")

        frame = _composition_table(run_dir, rank or "Consensus_Phylum", bool(exclude))
        if frame is None or frame.empty:
            return empty_state(
                "No taxonomy. Run the Databases stage with at least one reference database.",
            )
        graph = dcc.Graph(figure=stacked_composition_figure(frame, rank or "Consensus_Phylum"), config=_GRAPH_CONFIG)
        warnings = _host_warnings(run_dir)
        return html.Div([*warnings, graph]) if warnings else graph

    # ── Bloco G — exports ────────────────────────────────────────────────
    @app.callback(
        Output("results-exports", "children"),
        Input("store-run-config", "data"),
        Input("store-databases-outputs", "data"),
        State("store-project", "data"),
    )
    def _render_exports(run_config_data, _db, project_data):
        run_dir, state = _state(run_config_data, project_data)
        if not run_dir:
            return empty_state("No run.")

        from core.config import get_runs_dir

        runs_root = Path(get_runs_dir())
        rows = []
        for label, relative, reason in _EXPORTS:
            path = run_dir / relative
            if path.exists():
                size = path.stat().st_size
                try:
                    href = f"/runs/{path.relative_to(runs_root).as_posix()}"
                except ValueError:
                    href = None
                rows.append(
                    {
                        "artefact": label,
                        "file": path.name,
                        "size": _human_size(size),
                        "status": "available",
                        "_href": href,
                    }
                )
            else:
                # Missing artifacts are listed greyed-out WITH the reason, rather than
                # omitted — otherwise the user cannot tell "not produced" from "bug".
                rows.append({"artefact": label, "file": "—", "size": "—", "status": reason, "_href": None})

        links = [
            html.Div(html.A(f"↓ {row['artefact']} — {row['file']} ({row['size']})", href=row["_href"], target="_blank"), className="download-row")
            for row in rows
            if row["_href"]
        ]
        table = data_table(
            data=[{k: v for k, v in row.items() if not k.startswith("_")} for row in rows],
            columns=[{"name": n.capitalize(), "id": n} for n in ("artefact", "file", "size", "status")],
            conditional=[
                {"if": {"filter_query": '{status} != "available"'}, "color": "#8b98aa", "fontStyle": "italic"},
            ],
        )
        return html.Div([table, html.Div(links, style={"marginTop": "10px"})])

    @app.callback(
        Output("results-download-all", "data"),
        Input("btn-download-all", "n_clicks"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _download_all(n_clicks, run_config_data, project_data):
        if not n_clicks:
            raise PreventUpdate
        run_dir, _ = _state(run_config_data, project_data)
        if not run_dir:
            raise PreventUpdate
        return _zip_download(run_dir)

    @app.callback(
        Output("results-download-formats", "data"),
        Output("results-formats-status", "children"),
        Input("btn-download-formats", "n_clicks"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _download_formats(n_clicks, run_config_data, project_data):
        """Plan 5.5: the export folder alone. Made now for a run older than it."""
        import io
        import zipfile

        from core.standard_export import export_files

        if not n_clicks:
            raise PreventUpdate
        run_dir, state = _state(run_config_data, project_data)
        files = export_files(run_dir, state) if state else {}
        if not files:
            return no_update, "There is no abundance table to export: the Analysis stage did not finish."
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
            for name, content in files.items():
                archive.writestr(f"{run_dir.name}_{name}", content)
        return dcc.send_bytes(buffer.getvalue(), f"{run_dir.name}_export.zip"), ""

    # ── Bloco H — methods text, citations, settings ────────────────────────────────────────
    @app.callback(
        Output("results-repro", "children"),
        Input("store-run-config", "data"),
        # The run is set before it has a record, so its stages finishing is what fills this in.
        Input("store-preprocess-outputs", "data"),
        Input("store-analysis-outputs", "data"),
        Input("store-databases-outputs", "data"),
        Input("store-phylo-outputs", "data"),
        State("store-project", "data"),
    )
    def _render_repro(run_config_data, _preprocess, _analysis, _databases, _phylo, project_data):
        run_dir, state = _state(run_config_data, project_data)
        if not state:
            return empty_state("No run.")
        from core.export import render_provenance
        from core.methods_text import describe_run

        methods = describe_run(state, run_dir)
        box = {"width": "100%", "background": "#0e141c", "color": "#c2ccd8", "border": "1px solid #202b3c", "borderRadius": "8px", "padding": "10px"}
        return html.Div(
            [
                html.Div(
                    "Written from the record of this run, so it says what ran, not what Setup shows now. Read it before using it, and add the "
                    "sampling, DNA extraction, PCR and sequencing.",
                    className="mini-note",
                ),
                dcc.Textarea(id="results-methods-text", value=methods.markdown, readOnly=True, style={**box, "height": "420px", "fontSize": "13px", "lineHeight": "1.5"}),
                html.Div("Every setting, version and checksum of the run (PROVENANCE.txt in the ZIP):", className="mini-note", style={"marginTop": "12px"}),
                dcc.Textarea(value=render_provenance(state.get("run_config") or {}) + _figure_settings(state), readOnly=True, style={**box, "height": "280px", "fontFamily": "monospace", "fontSize": "12px"}),
            ]
        )

    @app.callback(
        Output("results-download-methods", "data"),
        Input("btn-download-methods", "n_clicks"),
        Input("btn-download-bib", "n_clicks"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _download_methods(_methods, _bib, run_config_data, project_data):
        from core.methods_text import BIB_FILE, METHODS_FILE, describe_run

        run_dir, state = _state(run_config_data, project_data)
        if not state or not ctx.triggered_id or not ctx.triggered[0].get("value"):
            raise PreventUpdate
        methods = describe_run(state, run_dir)
        if ctx.triggered_id == "btn-download-bib":
            return dcc.send_string(methods.bib, f"{run_dir.name}_{BIB_FILE}")
        return dcc.send_string(methods.markdown, f"{run_dir.name}_{METHODS_FILE}")


# ── helpers ──────────────────────────────────────────────────────────────

def _zip_download(run_dir: Path):
    from core.export import run_zip
    from core.run_registry import load_run_state

    # The recipe travels with the deliverable: rendered from the run_config progress.json already
    # carries (never re-collected) plus the tool versions, so the ZIP is self-describing.
    buf = run_zip(run_dir, load_run_state(run_dir), [(tool, version) for tool, version, _ in _resolve_tool_versions()])
    return dcc.send_bytes(buf.getvalue(), f"{run_dir.name}.zip")


def _human_size(size: int) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1024.0
    return f"{size:.1f} GB"


# label, path relative to the run dir, reason it might be missing
#
# The taxonomy-derived rows below (relative composition) need a
# consensus, not merely a Databases stage that ran: with every reference skipped for
# lack of RAM there is no taxonomy to collapse, and they are legitimately absent. Their
# reason says so, because "the Databases stage did not run" would be a lie the user would go and
# try to fix.
_NO_TAXONOMY = "no taxonomy — the Databases stage did not run, or no source returned results"

_EXPORTS = [
    ("OTU table", "analysis/otu_matrix.csv", "the Analysis stage did not run"),
    ("Representative sequences (FASTA)", "analysis/pooled/otus.fasta", "the Analysis stage did not run"),
    ("ASVs (FASTA)", "analysis/dada2/asv_sequences.fasta", "DADA2 did not run"),
    ("ASV table", "analysis/dada2/asv_abundance.csv", "DADA2 did not run"),
    ("Taxonomy (consensus)", "databases/otu/taxonomy_consensus.csv", "the Databases stage did not run"),
    ("All hits", "databases/otu/taxonomy_hits.csv", "the Databases stage did not run"),
    ("Alpha diversity", "analysis/metrics/otu/alpha_diversity.csv", "the Analysis stage did not run"),
    ("Rarefaction curves", "analysis/metrics/otu/rarefaction.csv", "the Analysis stage did not run"),
    ("Relative composition (genus, %)", "databases/otu/taxa_tables/taxa_table_genus_relative.csv", _NO_TAXONOMY),
    ("Relative composition (species, %)", "databases/otu/taxa_tables/taxa_table_species_relative.csv", _NO_TAXONOMY),
    # The phylo artifacts sit under their runner's subdir (MAFFT/RAxML), not flat in the
    # set dir — the previous ``phylo/otu/tree.nwk`` never existed, so a completed tree
    # always read as "did not run". These paths match the default HYBRID mode the golden
    # freezes; the support tree is the Newick the viewer surfaces.
    ("Alignment", "phylo/otu/mafft/aligned.fasta", "the Phylo stage did not run"),
    ("Tree (Newick, with support)", "phylo/otu/raxml/raxml.raxml.support", "the Phylo stage did not run"),
]


def _funnel_steps(run_dir: Path, state: dict) -> list[dict]:
    """The read funnel, assembled from the tables each stage already persisted."""

    steps: list[dict] = []

    tracking = _metric_paths(state, "preprocess").get("read_tracking_csv")
    frame = _read_csv(tracking) if tracking else None
    if frame is not None and not frame.empty:
        for column, label in (
            ("input_reads", "Primers removed"),
            ("trimmed_reads", "After trimming"),
            ("assembled_reads", "Merged"),
        ):
            if column in frame.columns:
                total = float(frame[column].fillna(0).sum())
                if total > 0:
                    steps.append({"label": label, "reads": total})

    # Clustering and classification totals come from the analysis/databases artifacts.
    from analysis.results_summary import clustered_read_total, species_classified_total

    clustered = clustered_read_total(run_dir)
    if clustered:
        steps.append({"label": "Clustered (OTU/ASV)", "reads": float(clustered)})
    classified = species_classified_total(run_dir)
    if classified:
        steps.append({"label": "Classified", "reads": float(classified)})

    return steps if len(steps) >= 2 else []


def _databases_set_dir(run_dir: Path) -> Path:
    otu = run_dir / "databases" / "otu"
    return otu if otu.exists() else run_dir / "databases"


def _host_warnings(run_dir: Path) -> list:
    """Plan 1.6: the dominant feature of a sample whose family is not the declared host's."""
    from databases.host import read_host_warnings

    rows = read_host_warnings(_databases_set_dir(run_dir))
    return [
        html.Div(f"Host check, {row.get('sample_id')}: {row.get('warning')}", className="mini-note", style={"marginBottom": "6px", "padding": "6px 10px", "borderLeft": "3px solid var(--amber)", "background": "rgba(210,153,34,.06)"})
        for row in rows
    ]


def _composition_table(run_dir: Path, rank: str, exclude_host: bool):
    """Relative abundance per sample at ``rank``, as a taxon x sample frame."""
    import pandas as pd

    from analysis.analysis_metrics import load_matrix

    consensus = run_dir / "databases" / "otu" / "taxonomy_consensus.csv"
    if not consensus.exists():
        consensus = run_dir / "databases" / "taxonomy_consensus.csv"
    matrix_path = run_dir / "analysis" / "otu_matrix.csv"
    if not consensus.exists() or not matrix_path.exists():
        return None

    taxonomy = _read_csv(consensus)
    if taxonomy is None or rank not in taxonomy.columns:
        return None

    features, samples, counts = load_matrix(matrix_path)
    if not features or not samples:
        return None

    id_col = "feature_id" if "feature_id" in taxonomy.columns else "ASV_ID"
    if id_col not in taxonomy.columns:
        return None
    names = dict(zip(taxonomy[id_col].astype(str), taxonomy[rank]))
    host = _HOST_MARKERS
    # Plan 1.6: with a declared host, the marked features; otherwise the name list.
    from databases.host import read_host_features

    declared = read_host_features(_databases_set_dir(run_dir))

    rows = []
    for index, feature in enumerate(features):
        # A rank column with no assignments comes back as float NaN, not "", so coerce
        # before touching it — .strip() on a float is what took this callback down.
        taxon = str(names.get(feature, "") or "").strip()
        if not taxon or taxon.lower() in ("nan", "none"):
            taxon = "Unclassified"
        if exclude_host:
            lineage = taxon.lower()
            if taxon == "Unclassified":
                continue
            if feature in declared if declared is not None else any(marker in lineage for marker in host):
                continue
        rows.append({"taxon": taxon, **{sample: counts[s, index] for s, sample in enumerate(samples)}})

    if not rows:
        return None
    frame = pd.DataFrame(rows).groupby("taxon", as_index=False).sum()
    for sample in samples:
        total = frame[sample].sum()
        frame[sample] = frame[sample] / total * 100 if total else 0
    return frame


_HOST_MARKERS = ("chordata", "craniata", "actinopteri", "vertebrata", "mammalia", "micromesistius")


# Each tool announces its version differently, and several exit non-zero or print a
# citation when asked. A per-tool flag + pattern is the only way to get a version rather
# than "USAGE" or a bibliography entry into someone's methods section.
#
# The executable is resolved from core.config, NOT from $PATH: the pipeline runs the
# binary that BLASTN_PATH & friends point at, and reporting whatever `which` happens to
# find would put a version in a paper that never touched the data. On this machine those
# differ — $PATH has the broken blastn 2.9.0, while the pipeline uses 2.17.
_TOOL_VERSIONS = [
    ("vsearch", "VSEARCH_PATH", "--version", r"vsearch\s+v?([\d.]+)"),
    ("blastn", "BLASTN_PATH", "-version", r"blastn:\s*([\d.+]+)"),
    ("fastqc", "FASTQC_PATH", "--version", r"FastQC\s+v?([\d.]+)"),
    ("mafft", "MAFFT_PATH", "--version", r"v([\d.]+)"),
    # FastTree has no version flag. Its banner says "FastTree Version 2.2.0" with a capital
    # V, which the old case-sensitive pattern never matched, so every run record said
    # "unresolved" (thesis 4.7.1). -expert prints "Detailed usage for FastTree 2.2.0 ..."
    # and exits without reading stdin; the pattern accepts both forms.
    ("FastTree", "FASTTREE_PATH", "-expert", r"(?i)FastTree\s+(?:version\s+)?(\d+(?:\.\d+)+)"),
    ("RAxML-NG", "RAXML_PATH", "--version", r"RAxML-NG v\.\s*([\d.]+)"),
    ("Rscript", "RSCRIPT_PATH", "--version", r"version\s+([\d.]+)"),
    ("PEAR", "PEAR_PATH", "--version", r"PEAR\s+v?([\d.]+)"),
]


def _resolve_tool_versions() -> list[tuple[str, str, Optional[str]]]:
    """``(tool, version, resolved_path)`` for each pipeline binary.

    Resolved from the CONFIGURED path (``core.config``), NOT ``$PATH``: the pipeline runs
    the binary those settings point at, and reporting whatever ``which`` finds would put a
    version in a paper that never touched the data (on this box $PATH's blastn is 2.9.0
    while the pipeline uses 2.17). One resolver, so the Results block and the ZIP's
    PROVENANCE can never disagree on which versions a run used.
    """
    import re
    import shutil
    import subprocess

    import core.config as tool_config

    resolved_versions: list[tuple[str, str, Optional[str]]] = []
    for tool, setting, flag, pattern in _TOOL_VERSIONS:
        path = getattr(tool_config, setting, "") or ""
        resolved = shutil.which(path) or (path if Path(path).is_file() else None)
        if not resolved:
            resolved_versions.append((tool, "not installed", None))
            continue
        try:
            argv = [resolved, flag] if flag else [resolved]
            out = subprocess.run(argv, capture_output=True, text=True, timeout=15, input="")
            stream = f"{out.stdout or ''}\n{out.stderr or ''}"
            match = re.search(pattern, stream)
            version = match.group(1) if match else "installed (version not detected)"
        except Exception:
            version = "installed (version not detected)"
        resolved_versions.append((tool, version, resolved))
    return resolved_versions


def _figure_settings(state: dict) -> str:
    """What the figures of this page use, which no run records because no stage does it."""
    from analysis.ordination import MIN_PREVALENCE, ZERO_REPLACEMENT

    lines = [
        "", "Figures of the Results page", "-" * 46,
        "  Default ordination : Aitchison PCA (CLR)",
        f"  Zero replacement   : pseudocount = {ZERO_REPLACEMENT} (on counts)",
        f"  Minimum prevalence : {MIN_PREVALENCE} samples",
    ]
    depth = _metric_paths(state, "analysis").get("rarefaction_depth_csv") or _metric_paths(state, "analysis").get("otu.rarefaction_depth_csv")
    frame = _read_csv(depth) if depth else None
    if frame is not None and not frame.empty and "depth" in frame.columns:
        lines.append(f"  Rarefaction depth  : {int(frame['depth'].iloc[0]):,} reads")
    return "\n".join(lines) + "\n"


# ── per-stage KPI card builders ──────────────────────────────────────────

def _qc_card(run_dir, state, href, status):
    paths = _metric_paths(state, "qc")
    overview = _read_csv(paths.get("qc_overview_csv")) if paths.get("qc_overview_csv") else None
    value, hint = "—", None
    if overview is not None and not overview.empty:
        modules = _read_csv(paths.get("qc_module_status_csv")) if paths.get("qc_module_status_csv") else None
        if modules is not None and "status" in modules.columns:
            bad = int(modules["status"].astype(str).str.lower().isin(["warn", "fail"]).sum())
            total = len(modules)
            value = f"{(1 - bad / total) * 100:.0f}%" if total else "—"
            hint = f"{bad} modules in warn/fail"
        else:
            value = f"{len(overview)} files"
    return kpi(value, "QC — FastQC modules passed", hint=hint, href=href)


def _preprocess_card(run_dir, state, href, status):
    paths = _metric_paths(state, "preprocess")
    frame = _read_csv(paths.get("read_tracking_csv")) if paths.get("read_tracking_csv") else None
    value, hint = "—", None
    if frame is not None and not frame.empty and "pct_surviving" in frame.columns:
        value = f"{frame['pct_surviving'].mean():.0f}%"
        if "pct_assembled" in frame.columns:
            hint = f"mean assembly {frame['pct_assembled'].mean():.0f}%"
    return kpi(value, "Preprocess — reads kept", hint=hint, href=href)


def _analysis_card(run_dir, state, href, status):
    from core.run_registry import stage_record

    outputs = stage_record(state, "analysis").get("outputs") or {}
    sets = outputs.get("feature_sets") or []
    counts = []
    for entry in sets:
        fasta = Path(entry.get("fasta", ""))
        if fasta.exists():
            n = sum(1 for line in fasta.read_text(errors="replace").splitlines() if line.startswith(">"))
            counts.append(f"{n} {entry['key'].upper()}s")
    value = " · ".join(counts) if counts else "—"

    paths = _metric_paths(state, "analysis")
    chimera = _read_csv(paths.get("otu.chimera_stats_csv") or paths.get("chimera_stats_csv")) if paths else None
    hint = None
    if chimera is not None and not chimera.empty:
        for column in ("pct_chimeric_reads", "chimeric_read_pct", "pct_reads"):
            if column in chimera.columns:
                hint = f"{float(chimera[column].iloc[0]):.1f}% chimeric reads"
                break
    return kpi(value, "Analysis — features", hint=hint, href=href)


def _databases_card(run_dir, state, href, status):
    consensus = run_dir / "databases" / "otu" / "taxonomy_consensus.csv"
    if not consensus.exists():
        consensus = run_dir / "databases" / "taxonomy_consensus.csv"
    frame = _read_csv(consensus) if consensus.exists() else None
    value, hint = "—", None
    if frame is not None and not frame.empty and "Consensus_Genus" in frame.columns:
        from databases.database_metrics import count_to_genus_or_deeper

        named = count_to_genus_or_deeper(frame.fillna("").astype(str).to_dict("records"))
        value = f"{named / len(frame) * 100:.0f}%"
        conflicts = run_dir / "databases" / "otu" / "conflict_report.csv"
        if conflicts.exists():
            report = _read_csv(conflicts)
            if report is not None:
                hint = f"{len(report)} conflicts between sources"
    return kpi(value, "Databases — classified to genus or species", hint=hint, href=href)


def _phylo_card(run_dir, state, href, status):
    paths = _metric_paths(state, "phylo")
    value, hint = "—", None
    from ui.feature_sets import phylo_tree_path

    support = _read_csv(paths.get("otu.support_csv") or paths.get("support_csv")) if paths else None
    tree = phylo_tree_path(run_dir, "otu")
    if tree:
        text = Path(tree).read_text(errors="replace")
        value = f"{text.count(',') + 1} tips"
    if support is not None and not support.empty and "support" in support.columns:
        hint = f"suporte mediano {support['support'].median():.0f}"
    return kpi(value, "Phylo — sequences in the tree", hint=hint, href=href)
