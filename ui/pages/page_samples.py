"""Samples page."""

from __future__ import annotations

from dash import dcc, html

from ui.components.sample_table import render_sample_table
from ui.host_import import host_card
from ui.server_folders import server_folder_card


def layout():
	return html.Div(
		[
			html.Div([html.Div("Samples", className="page-title"), html.Div("Upload FASTQ files and inspect the detected sample structure.", className="page-sub")], className="page-header"),
			html.Div(id="samples-active-project"),
			html.Div(
				[
				dcc.Upload(
					id="upload-fastq",
					multiple=True,
					# The whole upload travels through the page as base64 in memory: past a few
					# hundred MB browsers give up (Firefox at ~150 MB). Large runs: a server folder.
					max_size=2 * 1024 * 1024 * 1024,
					accept=".fastq,.fastq.gz,.fq,.fq.gz,.zip,.tar.gz,.rar",
					children=html.Div(
						[
							html.Div("⇪", className="upload-zone-icon"),
							html.Div("Drag and drop FASTQ files, a ZIP archive, or browse", className="upload-zone-text"),
							html.Div("Accepted: .fastq, .fastq.gz, .fq, .fq.gz, .zip. Up to a few hundred MB; larger runs: a folder on the server, below.", className="upload-zone-sub"),
						],
						className="upload-zone",
					),
					className="upload-zone",
				),
				# Plan 3.5: in 8 MB parts that resume after an interruption (assets/chunked_upload.js).
				html.Div(
					[
						html.Label("Large files from this computer (sent in parts; choose the same files again to resume): ", className="mini-note"),
						# Dash has no file <input>: assets/chunked_upload.js puts one in this slot.
						html.Div(id="chunked-upload-slot", style={"display": "inline-block"}),
						html.Div(id="chunked-upload-progress", className="mini-note"),
						dcc.Store(id="store-chunked-upload", storage_type="memory"),
					],
					style={"marginTop": "8px"},
				),
				html.Div([html.Div("Ready for upload", className="badge badge-green"), html.Div("The sample detector will split PE runs and preserve SE routing.", className="empty-state-sub")], className="control-row"),
					html.Button("Clear samples", id="btn-clear-samples", className="btn-parafish", style={"marginTop": "8px"}),
				],
			className="card card-body",
			),
			# Plan 3.5: large runs, read in place from a data folder of the server.
			server_folder_card(),
			html.Div(id="samples-upload-status", className="chip-list"),
			html.Div(id="samples-table", children=render_sample_table([], selectable=True)),
			# Plan 1.6 / 5.2: the host of many samples at once, from the lab's sample sheet.
			host_card(),
		],
		className="page-stack",
	)