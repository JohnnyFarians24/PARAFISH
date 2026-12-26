"""References (plan 3.4): what is installed, which versions, and what a run will use.

Only shows. Installing downloads gigabytes and changes what everybody's runs use, so it is done
by whoever runs the server, with ``parafish db fetch``.
"""

from __future__ import annotations

from dash import dcc, html


def layout():
    return html.Div(
        [
            html.Div(
                [
                    html.Div("References", className="page-title"),
                    html.Div("The databases that give names to the sequences: what is installed on this computer.", className="page-sub"),
                ],
                className="page-header",
            ),
            html.Div(
                [
                    html.Div("Installed", className="card-title"),
                    dcc.Loading(html.Div(id="references-installed"), type="dot"),
                    html.Div(
                        [
                            "To install or update, whoever runs the server types ",
                            html.Code("parafish db fetch"),
                            " (SILVA, PR2 and the NCBI taxonomy) or the name of another, such as ",
                            html.Code("parafish db fetch midori2"),
                            ". With Docker: ",
                            html.Code("docker compose exec parafish parafish db fetch"),
                            ".",
                        ],
                        className="mini-note",
                        style={"marginTop": "10px"},
                    ),
                ],
                className="card card-body",
            ),
            html.Div(
                [
                    html.Div("What a run uses", className="card-title"),
                    html.Div("A path written in .env wins over what is installed.", className="mini-note"),
                    dcc.Loading(html.Div(id="references-in-use"), type="dot"),
                ],
                className="card card-body",
            ),
        ],
        className="main-content",
    )
