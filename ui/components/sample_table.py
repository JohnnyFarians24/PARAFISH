"""Reusable sample table component."""

from __future__ import annotations

from dash import dcc, html

from core.models import SAMPLE_TYPE_LABELS, SAMPLE_TYPES, sample_type_of


def _mode_badge(mode: str):
	mode_upper = str(mode).upper()
	css_class = "badge-teal" if mode_upper == "SE" else "badge-purple"
	return html.Span(mode_upper, className=f"badge {css_class}")


def _marker_badge(marker: str, source: str = ""):
	# ``or "OTHER"``, not ``.get(..., "OTHER")``: the key is always present and often
	# holds None (no marker token in the file name), so the dict default never fired
	# and the column rendered the literal "NONE" — a value the pipeline never assigns
	# and a reader takes for "not filled in yet" rather than "resolved to OTHER".
	marker_upper = str(marker or "OTHER").upper()
	css_map = {
		"COI": "badge-sand",
		"18S": "badge-amber",
		"ITS": "badge-blue",
		"28S": "badge-purple",
		"12S": "badge-teal",
		"16S": "badge-green",
	}
	css_class = css_map.get(marker_upper, "badge-purple")
	return html.Span(marker_upper, className=f"badge {css_class}", title=source or None)


def render_sample_table(samples: list[dict] | None, selectable: bool = False, run_marker: str = "", table: str = "samples"):
	"""``run_marker`` overrides the per-sample guess when the run resolved one.

	The column used to show only what a regex found in each file name. Once the primer
	preset decides the marker (Task 1), that per-sample guess is no longer what the run
	acts on, and showing it is showing a number nobody uses.

	``table`` names the page the table is on. Samples and Setup both have one, of the same
	samples: without it their cells have the same ids, and Dash gives the value of one for the other.
	"""
	rows = samples or []
	effective_marker = str(run_marker or "").strip()
	base_headers = ["ID", "Label", "Mode", "Marker", "Status"]
	# Negative controls and experimental groups are only editable in the selectable
	# view (where the run is configured); the read-only view just lists the samples.
	headers = ["", *base_headers, "Type", "Group", "Host"] if selectable else base_headers
	head = html.Thead(html.Tr([html.Th(col) for col in headers]))
	body_rows = []
	for idx, sample in enumerate(rows):
		sample_id = sample.get("internal_id") or sample.get("internal_sample_id") or str(idx)
		cells = []
		if selectable:
			cells.append(
				html.Td(
					dcc.Checklist(
						options=[{"label": "", "value": "selected"}],
						value=["selected"] if sample.get("selected") else [],
						id={"type": "sample-checkbox", "index": sample_id, "table": table},
						style={"margin": "0"},
					)
				)
			)
		cells.extend(
			[
				html.Td(sample.get("internal_id", ""), className="table-id"),
				html.Td(sample.get("display_label", "")),
				html.Td(_mode_badge(sample.get("mode", "SE"))),
				html.Td(
					_marker_badge(effective_marker, "run marker, resolved from the primer preset")
					if effective_marker
					else _marker_badge(sample.get("marker"), "inferred from the file name")
				),
				html.Td(html.Span(sample.get("status", "pending"), className=f"badge badge-{sample.get('status_color', 'purple')}")),
			]
		)
		if selectable:
			cells.append(
				html.Td(
					dcc.Dropdown(
						id={"type": "sample-type", "index": sample_id, "table": table},
						options=[{"label": SAMPLE_TYPE_LABELS[value], "value": value} for value in SAMPLE_TYPES],
						value=sample_type_of(sample.get("sample_type"), bool(sample.get("is_control"))),
						clearable=False,
						searchable=False,
						style={"width": "190px"},
					),
					title=(
						"Blanks (field, extraction, PCR, other) are the reference of the contamination screen; "
						"a positive control is left out of it. Every control is kept out of diversity and prevalence."
					),
				)
			)
			cells.append(
				html.Td(
					dcc.Input(
						id={"type": "sample-group", "index": sample_id, "table": table},
						value=sample.get("group") or "",
						placeholder="e.g. site A",
						debounce=True,
						style={"width": "110px"},
					),
					title="Experimental group (site, host, treatment) used for grouped comparisons",
				)
			)
			cells.append(
				html.Td(
					dcc.Input(
						id={"type": "sample-host", "index": sample_id, "table": table},
						value=sample.get("host") or "",
						placeholder="e.g. Gadus morhua",
						debounce=True,
						style={"width": "190px"},
					),
					title="Host species of the sample: its features are marked as host and left out of the parasite reports",
				)
			)
		body_rows.append(html.Tr(cells))
	if not body_rows:
		body_rows.append(html.Tr(html.Td("No samples loaded yet.", colSpan=len(headers), className="empty-state-sub")))
	return html.Div(html.Table([head, html.Tbody(body_rows)], className="parafish-table"), className="card")