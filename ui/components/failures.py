"""What failed in a run, as shown on Progress, Results and the page of each stage (plan 3.8)."""

from __future__ import annotations

from typing import Iterable, Optional

from dash import html

from core.failures import ERROR, STAGES, Failure, run_failures

_SHOWN_SAMPLES = 8


def failure_block(item: Failure):
    is_error = item.severity == ERROR
    rows = [("What happened", item.message)]
    if item.samples:
        more = f" and {len(item.samples) - _SHOWN_SAMPLES} more" if len(item.samples) > _SHOWN_SAMPLES else ""
        rows.append(("Samples", ", ".join(item.samples[:_SHOWN_SAMPLES]) + more))
    rows += [("Probable cause", item.cause), ("What to do", item.action)]
    if item.log:
        rows.append(("Log", item.log))
    return html.Div(
        [
            html.Div(
                [
                    html.Span(item.stage, className=f"badge {'badge-red' if is_error else 'badge-amber'}"),
                    html.Span(item.title, className="failure-title"),
                ],
                className="failure-head",
            ),
            *[html.Div([html.Span(label, className="failure-label"), html.Span(text)], className="failure-row") for label, text in rows],
        ],
        className=f"failure {'failure-error' if is_error else 'failure-warning'}",
    )


def failures_panel(state: Optional[dict], run_dir=None, stage: Optional[str] = None, errors_only: bool = False):
    """Every failure of the run, or only those of one ``stage``; ``""`` when there is none."""
    items: Iterable[Failure] = run_failures(state, run_dir)
    if stage:
        # A crash before any stage started is nobody's page but belongs on all of them.
        items = [item for item in items if item.stage == stage or (item.stage not in STAGES and item.severity == ERROR)]
    if errors_only:
        items = [item for item in items if item.severity == ERROR]
    items = list(items)
    if not items:
        return ""
    errors = sum(item.severity == ERROR for item in items)
    heading = "What went wrong and what to do" if errors else "The run finished, with warnings"
    return html.Div([html.Div(heading, className="card-title"), *[failure_block(item) for item in items]], className="failures")
