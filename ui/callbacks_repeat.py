"""Plan 3.2: "Repeat from Databases" on a finished run.

The button fills Setup with the settings the run was made with, as the run itself recorded
them, and opens it. The person changes what they want to try (another reference, another
cutoff) and presses Run as always: a new run, which takes the earlier stages from the old one
(:mod:`core.stage_reuse`). Nothing starts by itself and the old run is not changed.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from dash import Input, Output, State, html, no_update
from dash.exceptions import PreventUpdate

from core import stage_reuse
from ui.callbacks_samples import remember_samples
from ui.runtime_state import SAMPLE_DETAILS, resolve_project_data, run_sample_details, slugify

REPEAT_OPTIONS = [{"label": f"from {stage}", "value": stage} for stage in stage_reuse.CHAIN]
STAGE_IDS = ("qc", "preprocess", "analysis", "databases", "phylo")


def _percent(fraction):
    return round(float(fraction or 0) * 100, 6)


# Setup field -> (group of the recorded parameters, name in it, how it is shown).
_FIELDS = {
    "setup-trim-leading": ("trimmomatic", "leading", None),
    "setup-trim-trailing": ("trimmomatic", "trailing", None),
    "setup-trim-minlen": ("trimmomatic", "minlen", None),
    "setup-merger": ("pear", "merger", None),
    "setup-merge-order": ("pear", "order", None),
    "setup-merge-max-diffs": ("pear", "max_diffs", None),
    "setup-pear-min-overlap": ("pear", "min_overlap", None),
    "setup-pear-min-length": ("pear", "min_length", None),
    "setup-pear-max-length": ("pear", "max_length", None),
    "setup-pear-pvalue": ("pear", "p_value", None),
    "setup-vsearch-id": ("vsearch", "id", None),
    "setup-vsearch-maxee": ("vsearch", "fastq_maxee", None),
    "setup-vsearch-minlen": ("vsearch", "fastq_minlen", None),
    "setup-vsearch-minsize": ("vsearch", "min_unique_size", None),
    "setup-primer-preset": ("vsearch", "primer_preset", None),
    "setup-primer-fwd": ("vsearch", "primer_fwd", None),
    "setup-primer-rev": ("vsearch", "primer_rev", None),
    "setup-dada2-truncF": ("dada2", "truncLen_F", None),
    "setup-dada2-truncR": ("dada2", "truncLen_R", None),
    "setup-dada2-maxeeF": ("dada2", "maxEE_F", None),
    "setup-dada2-maxeeR": ("dada2", "maxEE_R", None),
    "setup-dada2-input": ("dada2", "input", None),
    "setup-dada2-pool": ("dada2", "pool", None),
    "setup-sintax-cutoff": ("vsearch", "sintax_cutoff", None),
    "setup-ncbi-evalue": ("vsearch", "ncbi_evalue", str),
    "setup-ncbi-maxhits": ("vsearch", "ncbi_maxhits", None),
    "setup-db-consensus": ("vsearch", "db_consensus", None),
    "setup-species-threshold": ("vsearch", "species_threshold", None),
    "setup-detection-min-reads": ("vsearch", "detection_min_reads", None),
    "setup-detection-min-relative": ("vsearch", "detection_min_relative_abundance", _percent),
    "setup-contaminant-threshold": ("vsearch", "contaminant_threshold", None),
    "setup-host-sequences": ("vsearch", "host_sequences", lambda path: path or ""),
    "setup-remote-fresh": ("vsearch", "remote_fresh", lambda on: ["on"] if on else []),
    "setup-delete-intermediates": ("vsearch", "delete_intermediates", lambda on: ["on"] if on else []),
    "setup-threads": ("vsearch", "threads", None),
}
_OTHERS = (
    "setup-workflow-mode", "setup-analysis-method", "setup-trim-slidingwindow", "setup-genus-threshold", "setup-family-threshold",
    "setup-db-sources", "setup-bold-db", "setup-bold-mode", "setup-phylo-mode", "setup-raxml-bootstraps", "setup-phylo-fast-above",
)
FIELD_IDS = (*_FIELDS, *_OTHERS, *(f"setup-enable-{stage}" for stage in STAGE_IDS))


def setup_values(recorded: dict) -> dict:
    """``{Setup field: value}`` from a run's ``run_config`` record. A setting not recorded is left out."""
    parameters = recorded.get("parameters")
    if not isinstance(parameters, dict):
        return {}
    values = {}
    for field, (group, name, show) in _FIELDS.items():
        settings = parameters.get(group) or {}
        if name in settings:
            values[field] = show(settings[name]) if show else settings[name]
    trimming, floor = parameters.get("trimmomatic") or {}, (parameters.get("vsearch") or {}).get("identity_floor") or {}
    bold, phylo = (parameters.get("databases") or {}).get("bold") or {}, parameters.get("phylo") or {}
    tree = phylo.get("tree") or {}
    enabled = parameters.get("enabled_stages") or {}
    stages = [bool(enabled.get(stage, True)) for stage in STAGE_IDS]
    found = {
        "setup-workflow-mode": "complete" if all(stages) else "one" if sum(stages) == 1 else "special",
        "setup-analysis-method": recorded.get("analysis_method"),
        "setup-trim-slidingwindow": f"{trimming['window_size']}:{trimming['window_quality']}" if {"window_size", "window_quality"} <= set(trimming) else None,
        "setup-genus-threshold": floor.get("genus"),
        "setup-family-threshold": floor.get("family"),
        "setup-db-sources": recorded.get("db_sources"),
        "setup-bold-db": bold.get("db"),
        "setup-bold-mode": bold.get("mode"),
        "setup-phylo-mode": phylo.get("mode"),
        "setup-raxml-bootstraps": tree.get("bs_trees"),
        "setup-phylo-fast-above": tree.get("fast_above"),
        **{f"setup-enable-{stage}": on for stage, on in zip(STAGE_IDS, stages)},
    }
    values.update({field: value for field, value in found.items() if value is not None})
    return values


def _run_samples(state: dict) -> set:
    record = state.get("preprocess_record") or {}
    named = {str(sample.get("internal_id")) for sample in record.get("next_samples") or []}
    return named or {str(name) for name in (state.get("qc_record") or {}).get("outputs") or {}}


def register_callbacks(app: Any) -> None:
    @app.callback(
        *[Output(field, "value", allow_duplicate=True) for field in FIELD_IDS],
        Output("setup-reuse-from", "value"),
        Output("store-custom-db", "data", allow_duplicate=True),
        Output("setup-custom-db-status", "children", allow_duplicate=True),
        Output("store-samples", "data", allow_duplicate=True),
        Output("setup-repeat-note", "children"),
        Output("url", "pathname", allow_duplicate=True),
        Output("results-repeat-status", "children"),
        Input("btn-repeat-run", "n_clicks"),
        State("results-repeat-from", "value"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        State("store-samples", "data"),
        prevent_initial_call=True,
    )
    def _repeat_run(n_clicks, stage, run_config_data, project_data, samples_data):
        if not n_clicks:
            raise PreventUpdate
        from core.run_registry import load_run_state, run_dir_for

        def refuse(message):
            return *[no_update] * len(FIELD_IDS), no_update, no_update, no_update, no_update, no_update, no_update, html.Div(message, className="badge badge-amber")

        run_dir = run_dir_for(run_config_data, project_data)
        state = load_run_state(run_dir) if run_dir else {}
        recorded = (state or {}).get("run_config") or {}
        values = setup_values(recorded)
        if not values:
            return refuse("This run did not record its settings, so it cannot be repeated from here. Start a new run in Setup.")
        project = resolve_project_data(project_data).get("project_name") or ""
        if slugify(project or "project") != run_dir.parent.name:
            return refuse(f"This run belongs to the project {run_dir.parent.name}. Load that project first.")
        samples = list((samples_data or {}).get("samples") or [])
        used = _run_samples(state)
        missing = sorted(used - {str(sample.get("internal_id")) for sample in samples})
        if missing:
            return refuse(f"These samples of the run are no longer in the project: {', '.join(missing)}.")
        if used:
            samples = [{**sample, "selected": str(sample.get("internal_id")) in used} for sample in samples]
        # As the run had them: a host or a blank changed since would make it another run.
        details = run_sample_details(run_dir, state)
        samples = [
            {**{key: value for key, value in sample.items() if key not in SAMPLE_DETAILS}, **details[str(sample.get("internal_id"))]}
            if str(sample.get("internal_id")) in details else sample
            for sample in samples
        ]

        custom = (recorded["parameters"].get("vsearch") or {}).get("custom_db_path")
        custom_store, custom_status = {}, ""
        if custom:
            name = Path(custom).name
            if Path(custom).is_file():
                custom_store = {"path": custom, "kind": recorded["parameters"]["vsearch"].get("custom_db_kind") or "", "filename": name}
                custom_status = html.Div(f"✓ {name} (from the run being repeated)", className="badge badge-green")
            else:
                custom_status = html.Div(f"The run used {name}, which is no longer on the server.", className="badge badge-amber")
        note = html.Div(
            f"Settings of run {run_dir.name} loaded, to repeat from {stage}. Change what you want to try and press Run Pipeline. "
            f"A change to an earlier stage repeats that stage too.",
            className="badge badge-blue",
        )
        return (
            *[values.get(field, no_update) for field in FIELD_IDS], stage, custom_store, custom_status,
            remember_samples(project_data, {**(samples_data or {}), "samples": samples}), note, "/setup", "",
        )

    @app.callback(
        Output("results-run-file", "data"),
        Output("results-repeat-status", "children", allow_duplicate=True),
        Input("btn-run-file", "n_clicks"),
        State("store-run-config", "data"),
        State("store-project", "data"),
        prevent_initial_call=True,
    )
    def _save_run_file(n_clicks, run_config_data, project_data):
        """Plan 3.3: the run as a file for ``parafish run`` (core/run_file.py)."""
        if not n_clicks:
            raise PreventUpdate
        from core.run_file import of_run
        from core.run_registry import run_dir_for

        run_dir = run_dir_for(run_config_data, project_data)
        text = of_run(run_dir) if run_dir else None
        if text is None:
            return no_update, html.Div("This run was made by a version that did not keep what was asked, so it cannot be saved as a file.", className="badge badge-amber")
        return {"content": text, "filename": f"{run_dir.parent.name}_{run_dir.name}.toml", "type": "application/toml"}, ""

    @app.callback(
        Output("setup-repeat-note", "children", allow_duplicate=True),
        Input("btn-run-pipeline", "n_clicks"),
        prevent_initial_call=True,
    )
    def _clear_note(_n_clicks):
        return ""
