"""Unified pipeline setup page."""

from __future__ import annotations

import dash_bootstrap_components as dbc
from dash import dcc, html

from core.config import MIN_UNIQUE_SIZE
from core.models import AnalysisBranch, RunConfig

# RunConfig is the single source of every default a Setup control stands for. A literal
# typed into a control is a second source, and it is the one that reaches a UI run: the
# sliding window (4:15), the RAxML bootstraps (100) and the BOLD mode (1) each disagreed
# with RunConfig (4:20, 10, 2), so a UI run and a headless run used different parameters.
_RUN_DEFAULTS = RunConfig(run_id="", samples=[], branch=AnalysisBranch.VSEARCH)
_DEFAULT_SLIDINGWINDOW = f"{_RUN_DEFAULTS.trimmomatic_params['window_size']}:{_RUN_DEFAULTS.trimmomatic_params['window_quality']}"


def _param_label(text: str, tooltip: str):
    return html.Div(
        [
            html.Label(text, className="form-label"),
            html.Span(
                "ⓘ",
                title=tooltip,
                style={
                    "cursor": "help",
                    "marginLeft": "6px",
                    "color": "var(--text-2)",
                    "fontSize": "12px",
                },
            ),
        ],
        style={"display": "flex", "alignItems": "center"},
    )


def _advanced(children, label: str = "Advanced settings (optional)"):
    """Collapse rarely-changed parameters behind a native disclosure.

    Keeps every input (and its id) in the DOM so callbacks still read them, while
    decluttering the default view — sensible defaults cover the common case.
    """
    return html.Details(
        [
            html.Summary(label, className="advanced-summary"),
            html.Div(children, className="advanced-body"),
        ],
        className="advanced-block",
    )


def _workflow_mode_card():
    return html.Div(
        [
            html.Div("Workflow mode", className="card-title"),
            dcc.RadioItems(
                id="setup-workflow-mode",
                options=[
                    {"label": "Complete", "value": "complete"},
                    {"label": "Special", "value": "special"},
                    {"label": "One", "value": "one"},
                ],
                value="complete",
                className="radio-group",
                labelStyle={"display": "inline-block", "marginRight": "12px"},
            ),
        ],
        className="card card-body",
        style={"marginBottom": "12px"},
    )


def _qc_card():
    return html.Div(
        [
            html.Div(
                [
                    html.Span("1 · Check read quality", className="card-title"),
                    dbc.Switch(
                        id="setup-enable-qc",
                        label="ON",
                        value=True,
                    ),
                ],
                className="card-header",
            ),
            html.Div("FastQC has no manual parameters.", className="empty-state-sub card-body"),
        ],
        className="card",
        style={"marginBottom": "12px"},
    )


def _preprocess_card():
    return html.Div(
        [
            html.Div(
                [
                    html.Span("2 · Clean & merge reads", className="card-title"),
                    dbc.Switch(
                        id="setup-enable-preprocess",
                        label="ON",
                        value=True,
                    ),
                ],
                className="card-header",
            ),
            html.Div(
                [
                    html.Div("Merges paired reads (VSEARCH) and leaves their quality to the expected-error filter; Trimmomatic trims single-end reads, and paired reads when the order is 'Trim, then merge'. Defaults work for most Illumina runs.", className="empty-state-sub"),
                    _advanced(
                        [
                            html.Div("Trimmomatic", className="param-section-title"),
                            _param_label("LEADING", "Removes low-quality bases from the 5' end. Higher = more aggressive. Default: 3."),
                            dcc.Input(id="setup-trim-leading", type="number", value=3, min=0, max=30, className="dash-input"),
                            _param_label("TRAILING", "Removes low-quality bases from the 3' end. Higher = more aggressive. Default: 3."),
                            dcc.Input(id="setup-trim-trailing", type="number", value=3, min=0, max=30, className="dash-input"),
                            _param_label("SLIDINGWINDOW", f"Window:quality — scans a window of N bases and cuts when average quality drops below threshold. Default: {_DEFAULT_SLIDINGWINDOW}."),
                            dcc.Input(id="setup-trim-slidingwindow", type="text", value=_DEFAULT_SLIDINGWINDOW, className="dash-input"),
                            _param_label("MINLEN", "Minimum read length after trimming. Reads shorter than this are discarded. Default: 50."),
                            dcc.Input(id="setup-trim-minlen", type="number", value=50, min=20, max=500, className="dash-input"),
                            html.Hr(),
                            html.Div("Read merging (PE only)", className="param-section-title"),
                            _param_label(
                                "Merger",
                                "VSEARCH (--fastq_mergepairs, open licence) by default. PEAR only if it is installed: its "
                                "licence (CC BY-NC-SA) forbids commercial use, so the image does not include it.",
                            ),
                            dcc.Dropdown(
                                id="setup-merger",
                                options=[{"label": "VSEARCH", "value": "vsearch"}, {"label": "PEAR (non-commercial licence)", "value": "pear"}],
                                value="vsearch",
                                clearable=False,
                                className="dash-dropdown",
                            ),
                            _param_label(
                                "Order",
                                "Trim first: Trimmomatic cuts low-quality ends, then the pairs are merged (the thesis order). "
                                "Merge first: the pairs are merged as they come out of primer removal and filtered "
                                "afterwards by expected errors, which keeps the overlap of long amplicons.",
                            ),
                            dcc.Dropdown(
                                id="setup-merge-order",
                                options=[
                                    {"label": "Trim, then merge", "value": "trim_first"},
                                    {"label": "Merge, then filter by expected errors", "value": "merge_first"},
                                ],
                                value="merge_first",
                                clearable=False,
                                className="dash-dropdown",
                            ),
                            _param_label("Min overlap", "Minimum overlap between forward and reverse reads for merging. Default: 10."),
                            dcc.Input(id="setup-pear-min-overlap", type="number", value=10, min=1, max=100, className="dash-input"),
                            _param_label("Min length", "Minimum length of the merged read. Default: 200."),
                            dcc.Input(id="setup-pear-min-length", type="number", value=200, min=20, max=1000, className="dash-input"),
                            _param_label("Max length", "Maximum length of the merged read. Default: 500. A primer pair of 12S or 16S changes both limits to those of its fragment."),
                            dcc.Input(id="setup-pear-max-length", type="number", value=500, min=50, max=2000, className="dash-input"),
                            _param_label("Max differences", "(VSEARCH) Most mismatches allowed in the overlap. Default: 10."),
                            dcc.Input(id="setup-merge-max-diffs", type="number", value=10, min=0, max=100, className="dash-input"),
                            _param_label("P-value", "(PEAR) Statistical threshold for assembly acceptance. Lower = stricter. Default: 0.01."),
                            dcc.Input(id="setup-pear-pvalue", type="number", value=0.01, min=0.0, max=1.0, step=0.001, className="dash-input"),
                        ]
                    ),
                ],
                className="card-body",
            ),
        ],
        className="card",
        style={"marginBottom": "12px"},
    )


def _analysis_card():
    return html.Div(
        [
            html.Div(
                [
                    html.Span("3 · Find OTUs / ASVs", className="card-title"),
                    dbc.Switch(
                        id="setup-enable-analysis",
                        label="ON",
                        value=True,
                    ),
                ],
                className="card-header",
            ),
            html.Div(
                [
                    html.Label("Method", className="form-label"),
                    dcc.RadioItems(
                        id="setup-analysis-method",
                        options=[
                            {"label": "VSEARCH (OTUs)", "value": "vsearch"},
                            {"label": "DADA2 (ASVs)", "value": "dada2"},
                            {"label": "Both", "value": "both"},
                        ],
                        value="both",
                        className="radio-group",
                        labelStyle={"display": "block", "marginBottom": "6px"},
                    ),
                    html.Div(
                        id="vsearch-params-panel",
                        children=[
                            html.Div("VSEARCH (OTUs)", className="param-section-title"),
                            _param_label("Identity threshold (--id)", "(VSEARCH) Minimum sequence similarity to cluster reads into an OTU. 0.97 = species-level OTU."),
                            dcc.Slider(
                                id="setup-vsearch-id",
                                min=0.80,
                                max=1.00,
                                step=0.01,
                                value=0.97,
                                marks={0.80: "0.80", 0.97: "0.97 OTU", 0.99: "0.99 ASV", 1.00: "1.00"},
                                tooltip={"placement": "bottom", "always_visible": True},
                            ),
                            _advanced(
                                [
                                    _param_label("Max expected errors", "(VSEARCH) Maximum number of expected errors per read. Higher = more permissive. Default: 1.0."),
                                    dcc.Input(id="setup-vsearch-maxee", type="number", value=1.0, min=0.1, max=5.0, step=0.1, className="dash-input"),
                                    _param_label("Min length (bp)", "(VSEARCH) Minimum amplicon length to retain after quality filtering. Default: 200; a primer pair of 12S or 16S changes it to that of its fragment."),
                                    dcc.Input(id="setup-vsearch-minlen", type="number", value=200, min=50, max=600, step=10, className="dash-input"),
                                    # The cutoff that takes effect is the slider of the Databases card
                                    # (setup-sintax-cutoff); this copy was never read, so it is hidden.
                                    html.Div(
                                        [
                                            _param_label("SINTAX cutoff", "(VSEARCH) Minimum bootstrap confidence to assign taxonomy. 0.8 = 80% confidence required."),
                                            dcc.Input(id="setup-vsearch-sintax", type="number", value=0.8, min=0.5, max=1.0, step=0.05, className="dash-input"),
                                        ],
                                        style={"display": "none"},
                                    ),
                                    _param_label(
                                        "Min unique size",
                                        "(VSEARCH) Drop unique sequences seen fewer than this many times before clustering. "
                                        "The default is 1 — singletons are KEPT. A rare parasite is present as few reads, and "
                                        "a floor of 2 deletes exactly that profile before clustering ever sees it; measured on "
                                        "this data it discarded a quarter of the library. Raise it only to buy back clustering "
                                        "time on a large host-dominated study, and read unmapped_reads to see what it cost.",
                                    ),
                                    # Not a literal: this field is what a run actually uses, and a number typed
                                    # here silently outranked PARAFISH_MIN_UNIQUE_SIZE. The 2 that used to sit
                                    # here is why every UI run clustered with singletons dropped while the
                                    # project's documented, deliberate default was 1.
                                    dcc.Input(id="setup-vsearch-minsize", type="number", value=MIN_UNIQUE_SIZE, min=1, max=10, step=1, className="dash-input"),
                                ]
                            ),
                            _param_label(
                                "PCR primers",
                                "Trimmomatic removes sequencing adapters, NOT the PCR primers. Left in place, the primer's "
                                "degenerate positions are treated as biological signal and can split one organism across "
                                "several OTUs. Pick the pair you amplified with, or enter the sequences.",
                            ),
                            dcc.Dropdown(
                                id="setup-primer-preset",
                                options=[
                                    {"label": "Auto — the standard pair for this run's marker", "value": "auto"},
                                    {"label": "None — do not strip primers", "value": ""},
                                    {"label": "18S V4 — TAReuk454FWD1 / TAReukREV3", "value": "18S_V4_TAReuk"},
                                    {"label": "COI — Folmer (LCO1490 / HCO2198)", "value": "COI_Folmer"},
                                    {"label": "COI — Leray (mlCOIintF / jgHCO2198)", "value": "COI_Leray"},
                                    {"label": "COI — mlCOIintF / LoboR1 (lab)", "value": "COI_Leray_LoboR1"},
                                    {"label": "COI — FishATL_Cocktail2 (fish, degenerate pair)", "value": "COI_FishATL_Cocktail2"},
                                    {"label": "12S — MiFish-U/E (fish, 170 bases)", "value": "12S_MiFish_UE"},
                                    {"label": "12S V5 — Riaz (vertebrates, 106 bases)", "value": "12S_Riaz_V5"},
                                    {"label": "16S — Berry, Fish16SF/D + 16s2R (fish, 200 bases)", "value": "16S_Berry_Fish"},
                                    {"label": "16S — 16Sar / 16Sbr (575 bases: too long to merge, use only R1)", "value": "16S_ArBr"},
                                ],
                                # "auto", not "": the old default was the same value as
                                # "do not strip primers", so an untouched control meant
                                # primers were kept — and looked like a deliberate choice.
                                value="auto",
                                clearable=False,
                                className="dash-dropdown",
                            ),
                            html.Div(id="setup-primer-lengths-note", className="mini-note"),
                            _advanced(
                                [
                                    _param_label("Forward primer", "Used instead of the preset. It is found in the reads by its sequence, with degenerate bases (IUPAC), and removed."),
                                    dcc.Input(id="setup-primer-fwd", type="text", placeholder="e.g. CCAGCASCYGCGGTAATTCC", debounce=True, className="dash-input"),
                                    _param_label("Reverse primer", "Used instead of the preset, written 5' to 3', as it was ordered. Found and removed in the same way."),
                                    dcc.Input(id="setup-primer-rev", type="text", placeholder="e.g. ACTTTCGTTCTTGATYRA", debounce=True, className="dash-input"),
                                ]
                            ),
                        ],
                        style={"display": "block", "marginTop": "12px"},
                    ),
                    html.Div(
                        id="dada2-params-panel",
                        children=[
                            html.Div("DADA2 (ASVs)", className="param-section-title"),
                            _advanced(
                                [
                                    _param_label(
                                        "Reads given to DADA2",
                                        "(DADA2) Its error model learns from the quality scores it receives, and filterAndTrim is its "
                                        "own quality filter. Default: the reads with only the primers removed.",
                                    ),
                                    dcc.Dropdown(
                                        id="setup-dada2-input",
                                        options=[
                                            {"label": "Primers removed only", "value": "primer_trimmed"},
                                            {"label": "After Trimmomatic", "value": "quality_trimmed"},
                                        ],
                                        value="primer_trimmed",
                                        clearable=False,
                                    ),
                                    _param_label(
                                        "Sample pooling",
                                        "(DADA2) Independent: each sample denoised alone. Pseudo: a second pass uses the variants found "
                                        "in two or more samples as priors, so a rare variant shared by samples is kept. Takes about twice as long.",
                                    ),
                                    dcc.Dropdown(
                                        id="setup-dada2-pool",
                                        options=[
                                            {"label": "Independent", "value": "false"},
                                            {"label": "Pseudo-pooling", "value": "pseudo"},
                                        ],
                                        value="false",
                                        clearable=False,
                                    ),
                                    _param_label(
                                        "TruncLen Forward",
                                        "(DADA2) Truncate forward reads to this length. 0 (both reads): chosen from the read qualities "
                                        "so that the pairs still overlap by 20 bases (quality_profile.csv, trunc_lengths.json), or so that 95% of the reads that can "
                                        "pass the filter still do when there is only one side. Disabled for ITS.",
                                    ),
                                    dcc.Input(id="setup-dada2-truncF", type="number", value=0, min=0, max=300, className="dash-input"),
                                    _param_label("TruncLen Reverse", "(DADA2) Truncate reverse reads to this length. 0 (both reads): chosen from the read qualities."),
                                    dcc.Input(id="setup-dada2-truncR", type="number", value=0, min=0, max=300, className="dash-input"),
                                    _param_label("MaxEE Forward", "(DADA2) Maximum expected errors in forward read. Reads above this are discarded. Default: 2."),
                                    dcc.Input(id="setup-dada2-maxeeF", type="number", value=2, min=1, max=10, className="dash-input"),
                                    _param_label("MaxEE Reverse", "(DADA2) Maximum expected errors in reverse read. Default: 2."),
                                    dcc.Input(id="setup-dada2-maxeeR", type="number", value=2, min=1, max=10, className="dash-input"),
                                ]
                            ),
                            html.Div(
                                id="dada2-its-warning",
                                children="ITS marker detected: truncation disabled.",
                                className="badge badge-amber",
                                style={"display": "none", "marginTop": "8px"},
                            ),
                        ],
                        style={"display": "block", "marginTop": "12px"},
                    ),
                ],
                className="card-body",
            ),
        ],
        className="card",
        style={"marginBottom": "12px"},
    )


def _databases_card():
    return html.Div(
        [
            html.Div(
                [
                    html.Span("4 · Identify species", className="card-title"),
                    dbc.Switch(
                        id="setup-enable-databases",
                        label="ON",
                        value=True,
                    ),
                ],
                className="card-header",
            ),
            html.Div(
                [
                    html.Div(
                        "Match your sequences against reference databases to find out which species are present.",
                        className="empty-state-sub",
                        style={"marginBottom": "10px"},
                    ),
                    html.Label("Reference databases", className="form-label"),
                    html.Div(id="setup-db-recommendation", className="badge badge-blue", style={"marginBottom": "8px", "whiteSpace": "normal"}),
                    dcc.Checklist(
                        id="setup-db-sources",
                        options=[
                            {"label": " SILVA — rRNA (18S)", "value": "silva"},
                            {"label": " PR2 — protists & eukaryotes", "value": "pr2"},
                            {"label": " BOLD — animals (COI barcodes)", "value": "bold"},
                            {"label": " NCBI — GenBank nucleotide", "value": "ncbi"},
                            *_package_options(),
                        ],
                        value=["silva", "pr2", "bold"],
                        className="checkbox-group source-checklist",
                        labelStyle={"display": "flex", "alignItems": "center", "gap": "4px", "marginBottom": "6px"},
                    ),
                    html.Div(id="setup-db-credits", className="mini-note"),
                    html.Hr(),
                    # ── Custom database upload (BLAST comparison) ──────────────
                    html.Label("Your own database (optional)", className="form-label"),
                    html.Div(
                        "Upload a FASTA file of reference sequences. Each of your OTUs/ASVs is compared "
                        "against it — matches show the species, and sequences with no match are flagged in red.",
                        className="empty-state-sub",
                        style={"marginBottom": "8px"},
                    ),
                    dcc.Upload(
                        id="setup-upload-custom-db",
                        children=html.Div(
                            [
                                html.Div("⬆ Drag & drop or click to choose a FASTA file", style={"fontWeight": "600"}),
                                html.Div(".fasta · .fa · .fasta.gz — up to 500 MB", className="empty-state-sub"),
                            ]
                        ),
                        className="upload-dropzone",
                        max_size=500 * 1024 * 1024,
                        multiple=False,
                    ),
                    # Plan 3.5: references too large for the browser, read in place.
                    dcc.Dropdown(
                        id="setup-server-custom-db",
                        options=[],
                        placeholder="…or a FASTA file in a data folder of the server (any size)",
                        style={"marginTop": "8px"},
                    ),
                    dcc.Loading(html.Div(id="setup-custom-db-status", style={"marginTop": "8px"}), type="dot"),
                    html.Div(
                        id="db-params-container",
                        children=[
                            _advanced([
                                html.Div(
                                [
                                    html.Label("SINTAX confidence cutoff (SILVA/PR2)"),
                                    dcc.Slider(
                                        id="setup-sintax-cutoff",
                                        min=0.5,
                                        max=1.0,
                                        step=0.05,
                                        value=0.8,
                                        marks={0.5: "50%", 0.8: "80%", 1.0: "100%"},
                                        tooltip={"placement": "bottom", "always_visible": True},
                                    ),
                                    html.Label("NCBI e-value"),
                                    dcc.Input(id="setup-ncbi-evalue", type="text", value="1e-10", style={"width": "120px"}),
                                    html.Label("NCBI max hits"),
                                    dcc.Input(id="setup-ncbi-maxhits", type="number", value=5, min=1, max=50, style={"width": "80px"}),
                                    html.Label("BOLD database number (1-8)"),
                                    dcc.Dropdown(
                                        id="setup-bold-db",
                                        options=[
                                            {"label": "1 — Animal Library (Public)", "value": 1},
                                            {"label": "2 — Animal Species-level (Public+Private)", "value": 2},
                                            {"label": "5 — Plant Library (Public)", "value": 5},
                                            {"label": "6 — Fungi Library (Public)", "value": 6},
                                        ],
                                        value=1,
                                        clearable=False,
                                    ),
                                    html.Label("BOLD mode"),
                                    dcc.Dropdown(
                                        id="setup-bold-mode",
                                        options=[
                                            {"label": "1 — Rapid Species Search", "value": 1},
                                            {"label": "2 — Genus and Species Search", "value": 2},
                                            {"label": "3 — Exhaustive Search", "value": 3},
                                        ],
                                        value=_RUN_DEFAULTS.bold_params["mode"],
                                        clearable=False,
                                    ),
                                    html.Label("Consensus method"),
                                    dcc.Dropdown(
                                        id="setup-db-consensus",
                                        options=[
                                            {"label": "LCA: deepest rank the sources that name it agree on", "value": "lca"},
                                            {"label": "Strict: every source must name the rank, and agree", "value": "strict"},
                                            {"label": "Majority: more than half of the sources agree", "value": "majority"},
                                        ],
                                        value="lca",
                                        clearable=False,
                                    ),
                                    # Plan 1.2: a SINTAX name is kept at a rank only if a global alignment to
                                    # the same reference reaches this identity to sequences of that taxon.
                                    html.Div(
                                        [
                                            _param_label(
                                                "Identity needed for a species / genus / family name (%)",
                                                "A SINTAX call is kept at a rank only if the feature aligns to reference sequences "
                                                "of that taxon with at least this identity; otherwise it moves up a rank. "
                                                "SINTAX confidence measures how stable the prediction is, not how close the match is. "
                                                "Defaults: 97 / 95 / 90.",
                                            ),
                                            html.Div(
                                                [
                                                    dcc.Input(id="setup-species-threshold", type="number", value=97, min=50, max=100, step=0.5, className="dash-input", style={"width": "80px"}),
                                                    dcc.Input(id="setup-genus-threshold", type="number", value=95, min=50, max=100, step=0.5, className="dash-input", style={"width": "80px"}),
                                                    dcc.Input(id="setup-family-threshold", type="number", value=90, min=50, max=100, step=0.5, className="dash-input", style={"width": "80px"}),
                                                ],
                                                style={"display": "flex", "gap": "8px"},
                                            ),
                                        ],
                                    ),
                                    # Plan 1.7: the detections table counts a taxon in a sample only above
                                    # these; the abundance table itself is never filtered.
                                    html.Div(
                                        [
                                            _param_label(
                                                "Detection: minimum reads per sample / minimum % of the sample's reads",
                                                "A feature counts as detected in a sample only with at least this many reads and this "
                                                "share of the sample's reads (detections.csv). The abundance table is not changed. "
                                                "Defaults: 3 reads, 0%.",
                                            ),
                                            html.Div(
                                                [
                                                    dcc.Input(id="setup-detection-min-reads", type="number", value=3, min=0, step=1, className="dash-input", style={"width": "80px"}),
                                                    dcc.Input(id="setup-detection-min-relative", type="number", value=0, min=0, max=100, step=0.001, className="dash-input", style={"width": "100px"}),
                                                ],
                                                style={"display": "flex", "gap": "8px"},
                                            ),
                                        ],
                                    ),
                                    # Plan 1.7: decontam's prevalence method over the blanks (sample type in
                                    # the Samples table); without blanks there is no screen.
                                    html.Div(
                                        [
                                            _param_label(
                                                "Contamination screen: decontam threshold",
                                                "Needs samples marked as blanks in the Samples table. A feature whose presence is "
                                                "skewed toward the blanks (decontam prevalence score under this value) is a "
                                                "contaminant: it is listed in contaminants.csv and is not a detection. Default 0.1; "
                                                "0.5 flags any feature more frequent in the blanks than in the samples.",
                                            ),
                                            dcc.Input(id="setup-contaminant-threshold", type="number", value=0.1, min=0, max=1, step=0.05, className="dash-input", style={"width": "80px"}),
                                        ],
                                    ),
                                    # Plan 3.6: remote answers are kept for some days.
                                    html.Div(
                                        dcc.Checklist(
                                            id="setup-remote-fresh",
                                            options=[{"label": " Ask NCBI and BOLD again what they already answered", "value": "on"}],
                                            value=[],
                                            className="checkbox-group",
                                        ),
                                        title=(
                                            "Their answers are kept for 30 days (PARAFISH_REMOTE_CACHE_DAYS) and a new run asks only about "
                                            "sequences without one. The results say how many were kept and from when. Turn this on to get "
                                            "today's answer for all of them."
                                        ),
                                    ),
                                    # Plan 3.7: the disk a finished run keeps.
                                    html.Div(
                                        dcc.Checklist(
                                            id="setup-delete-intermediates",
                                            options=[{"label": " Delete intermediate files when the run succeeds", "value": "on"}],
                                            value=[],
                                            className="checkbox-group",
                                        ),
                                        title=(
                                            "The reads after each step and the pooled sequences (most of a run's size: about 6 of a "
                                            "MiCOI run's 8.6 GB). Tables, OTU/ASV sequences, metrics and logs stay; re-running a "
                                            "stage then needs the stages before it again."
                                        ),
                                    ),
                                    # Plan 1.6: the host is declared per sample (Samples table); these
                                    # sequences catch a host the reference names wrongly.
                                    html.Div(
                                        [
                                            _param_label(
                                                "Host reference sequences (FASTA path in a data folder, optional)",
                                                "Features that align to these sequences with at least 97% identity are marked as host, "
                                                "whatever their consensus says. The host species of each sample is declared in the "
                                                "Samples table.",
                                            ),
                                            dcc.Input(id="setup-host-sequences", type="text", value="", placeholder="/data/reads/host_18S.fasta", debounce=True, className="dash-input", style={"width": "100%"}),
                                        ],
                                    ),
                                ],
                                style={"display": "grid", "gap": "8px"},
                            )
                            ]),
                        ],
                    ),
                ],
                className="card-body",
            ),
        ],
        className="card",
        style={"marginBottom": "12px"},
    )


def _package_options() -> list:
    """Plan 1.5: one option per reference package found in DB_PACKAGES_PATH."""
    from core.config import get_db_paths
    from databases.reference_package import PackageError, discover_packages, load_package, package_source_key

    options = []
    for name, path in sorted(discover_packages(get_db_paths().packages).items()):
        try:
            package = load_package(path)
        except PackageError:
            continue
        options.append({"label": f" {package.label} — {'/'.join(package.markers)} (local package)", "value": package_source_key(name)})
    return options


def _phylo_card():
    return html.Div(
        [
            html.Div(
                [
                    html.Span("5 · Build the tree", className="card-title"),
                    dbc.Switch(
                        id="setup-enable-phylo",
                        label="ON",
                        value=True,
                    ),
                ],
                className="card-header",
            ),
            html.Div(
                [
                    _param_label("Mode", "Choose the phylogenetic pipeline strategy: fast, robust, or hybrid."),
                    dcc.RadioItems(
                        id="setup-phylo-mode",
                        options=[
                            # PhyloMode's own values: with "fast" and "robust" the run
                            # did not recognise the choice and was always hybrid.
                            {"label": "Fast", "value": "fasttree"},
                            {"label": "Robust", "value": "raxml"},
                            {"label": "Hybrid", "value": "hybrid"},
                        ],
                        value="hybrid",
                        className="radio-group",
                        labelStyle={"display": "inline-block", "marginRight": "10px"},
                    ),
                    _advanced([
                        # MAFFT always runs with --auto --adjustdirection; these two
                        # controls were never read, so they are hidden rather than shown.
                        html.Div(
                            [
                                _param_label("MAFFT", "Alignment strategy used before phylogenetic tree inference."),
                                dcc.RadioItems(
                                    id="setup-mafft-mode",
                                    options=[
                                        {"label": "Auto", "value": "auto"},
                                        {"label": "Accurate", "value": "accurate"},
                                    ],
                                    value="auto",
                                    className="radio-group",
                                    labelStyle={"display": "inline-block", "marginRight": "10px"},
                                ),
                            ],
                            style={"display": "none"},
                        ),
                        _param_label("RAxML Bootstraps", "Number of bootstrap replicates used to assess branch support. Higher values improve precision but increase runtime. Recommended: 10-50 for testing, 100-500 for final analyses."),
                        dcc.Input(id="setup-raxml-bootstraps", type="number", min=10, max=1000, step=10, value=_RUN_DEFAULTS.phylo_params["bs_trees"], className="dash-input"),
                        # Plan 3.7: a RAxML-NG tree of thousands of OTUs takes hours.
                        _param_label(
                            "FastTree above (features)",
                            "Above this many OTUs/ASVs the tree is built with FastTree instead of RAxML-NG: the ML tree of "
                            "4,767 MiCOI OTUs took 7 h 20 min with RAxML-NG, minutes with FastTree. 0 = always as chosen above.",
                        ),
                        dcc.Input(id="setup-phylo-fast-above", type="number", min=0, step=100, value=_RUN_DEFAULTS.phylo_params["fast_above"], className="dash-input"),
                        dcc.Checklist(
                            id="setup-adjust-direction",
                            options=[{"label": "Adjust direction", "value": "on"}],
                            value=["on"],
                            className="checkbox-group",
                            style={"display": "none"},
                        ),
                    ]),
                ],
                className="card-body",
            ),
        ],
        className="card",
        style={"marginBottom": "12px"},
    )


def _run_button():
    return html.Div(
        [
            html.Div(
                [
                    _param_label("Threads", "Number of CPU threads to use per tool. Match to your machine's available cores."),
                    dcc.Input(id="setup-threads", type="number", value=8, min=1, max=128, className="dash-input"),
                    # Samples run one after the other; "Workers" was stored and never read.
                    html.Div(
                        [
                            _param_label("Workers", "Number of parallel sample workers. Higher = more RAM usage. Recommended: 2–4."),
                            dcc.Input(id="setup-workers", type="number", value=4, min=1, max=64, className="dash-input"),
                        ],
                        style={"display": "none"},
                    ),
                ],
                className="control-row",
            ),
            # Plan 3.2: what an earlier run already made does not have to be made again.
            html.Div(
                [
                    _param_label(
                        "Stages already made",
                        "A stage is taken from an earlier run of this project only when the reads, the settings, the versions of "
                        "the tools and PARAFISH itself are the same. The run's log says which stages were taken and from which run. "
                        "Answers of NCBI and BOLD change with time, so they are asked again unless you choose to repeat from Phylo.",
                    ),
                    dcc.Dropdown(
                        id="setup-reuse-from",
                        options=[
                            {"label": "Do not repeat what is the same as in an earlier run", "value": "auto"},
                            {"label": "Repeat from Preprocess", "value": "Preprocess"},
                            {"label": "Repeat from Analysis", "value": "Analysis"},
                            {"label": "Repeat from Databases", "value": "Databases"},
                            {"label": "Repeat from Phylo (keeps the taxonomy)", "value": "Phylo"},
                            {"label": "Run every stage again", "value": "never"},
                        ],
                        value="auto",
                        clearable=False,
                    ),
                ],
                style={"marginBottom": "8px"},
            ),
            html.Div(id="setup-run-target", style={"marginBottom": "8px"}),
            html.Button("Run Pipeline", id="btn-run-pipeline", className="btn-run"),
        ],
        className="card card-body",
    )


def layout():
    return html.Div(
        [
            html.Div(
                [
                    html.Div("Set up your run", className="page-title"),
                    html.Div("Pick the steps to run, add your own database if you have one, then press Run.", className="page-sub"),
                ],
                className="page-header",
            ),
            html.Div(id="setup-active-project"),
            html.Div(id="setup-repeat-note", style={"marginBottom": "8px"}),
            html.Div(
                [
                    html.Div(
                        [
                            _workflow_mode_card(),
                            _qc_card(),
                            _preprocess_card(),
                            _analysis_card(),
                            _databases_card(),
                            _phylo_card(),
                            _run_button(),
                        ],
                        style={"width": "400px", "flexShrink": "0"},
                    ),
                    html.Div(
                        [
                            html.Div(id="setup-preflight"),
                            html.Div(id="setup-samples-table"),
                            html.Div(id="setup-sample-count", className="badge badge-blue", style={"marginTop": "8px"}),
                        ],
                        style={"flex": "1", "minWidth": "0"},
                    ),
                ],
                style={"display": "flex", "gap": "20px", "alignItems": "flex-start"},
            ),
            html.Div(id="setup-run-status"),
        ],
        className="main-content",
    )
