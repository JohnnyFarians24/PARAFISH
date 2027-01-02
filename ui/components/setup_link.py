"""The line that says where an analysis starts, on the page of each stage.

These pages had a button of their own ("Run QC", "Run Preprocess"...) that ran the stage inside the
web server: without removing the primers, in a folder of its own and with no record of the run.
"""

from dash import dcc, html


def setup_link() -> html.Div:
    return html.Div(["This page shows a run. To start one, go to ", dcc.Link("Setup", href="/setup"), "."], className="mini-note control-row")
