"""An edit in the sample table changes that sample, in whichever row and page it is made.

The value was taken by position from the values of every cell, so an edit in any row but the
first stored the first row's value. The tables of Samples and Setup also shared their ids.
"""

import json

import pytest

from ui.components.sample_table import render_sample_table

FIELDS = {"sample-checkbox": "selected", "sample-type": "sample_type", "sample-group": "group", "sample-host": "host"}


def _samples():
    return [
        {"internal_id": name, "display_label": name, "selected": True, "sample_type": "sample", "is_control": False, "group": "first" if name == "a" else None, "host": "Gadus morhua" if name == "a" else None}
        for name in ("a", "b.1", "c")
    ]


def _cells(component, kind):
    """The (id, value) of every cell of one kind, in the order the page has them."""
    found, stack = [], [component]
    while stack:
        item = stack.pop()
        if isinstance(item, (list, tuple)):
            stack.extend(reversed(item))
        elif hasattr(item, "to_plotly_json"):
            if isinstance(getattr(item, "id", None), dict) and item.id["type"] == kind:
                found.append((item.id, item.value))
            stack.append(getattr(item, "children", None))
    return found


@pytest.fixture(scope="module")
def client():
    from app import create_app

    return create_app().server.test_client()


def _edit(client, kind, table, sample, value, samples=None, project=None):
    """What the browser sends when one cell changes, with both tables on the page."""
    samples = samples or _samples()
    dependency = next(d for d in client.get("/_dash-dependencies").get_json() if any(kind in str(i["id"]) for i in d["inputs"]))
    cells = [cell for name in ("samples", "setup") for cell in _cells(render_sample_table(samples, selectable=True, table=name), kind)]
    sent = [{"id": i, "property": "value", "value": value if (i["index"], i["table"]) == (sample, table) else v} for i, v in cells]
    changed = json.dumps({"index": sample, "table": table, "type": kind}, separators=(",", ":"))
    response = client.post("/_dash-update-component", json={
        "output": dependency["output"],
        "outputs": {"id": "store-samples", "property": dependency["output"].split(".", 1)[1]},
        "inputs": [sent],
        "state": [
            {"id": "store-samples", "property": "data", "value": {"files": ["kept"], "samples": samples}},
            {"id": "store-project", "property": "data", "value": project},
        ],
        "changedPropIds": [f"{changed}.value"],
    })
    if response.status_code == 204:
        return None
    assert response.status_code == 200, response.get_data(as_text=True)[-500:]
    return next(iter(response.get_json()["response"].values()))["data"]


@pytest.mark.parametrize("table", ["samples", "setup"])
@pytest.mark.parametrize("sample", ["a", "b.1", "c"])
@pytest.mark.parametrize(
    "kind, typed, stored",
    [
        ("sample-checkbox", [], False),
        ("sample-type", "pcr_blank", "pcr_blank"),
        ("sample-group", " north ", "north"),
        ("sample-host", "Merluccius_merluccius ", "Merluccius merluccius"),
    ],
)
def test_the_edit_goes_to_its_own_sample(client, table, sample, kind, typed, stored):
    data = _edit(client, kind, table, sample, typed)
    expected = _samples()
    for item in expected:
        if item["internal_id"] == sample:
            item[FIELDS[kind]] = stored
            if kind == "sample-type":
                item["is_control"] = True
    assert data == {"files": ["kept"], "samples": expected}


def test_a_sample_left_out_can_be_put_back(client):
    samples = _samples()
    samples[1]["selected"] = False
    data = _edit(client, "sample-checkbox", "setup", "b.1", ["selected"], samples)
    assert [item["selected"] for item in data["samples"]] == [True, True, True]


def test_drawing_the_table_again_changes_nothing(client):
    """It sends every cell with the value it has: an answer would draw the table again, without end."""
    for kind, value in (("sample-checkbox", ["selected"]), ("sample-type", "sample"), ("sample-group", ""), ("sample-host", "")):
        assert _edit(client, kind, "samples", "b.1", value) is None


def test_the_two_tables_share_no_id():
    ids = [json.dumps(i) for table in ("samples", "setup") for kind in FIELDS for i, _ in _cells(render_sample_table(_samples(), selectable=True, table=table), kind)]
    assert len(ids) == len(set(ids)) == 2 * 3 * len(FIELDS)


def test_setup_draws_its_own_table():
    import inspect

    from app import create_app

    draw = next(inspect.unwrap(item["callback"]) for key, item in create_app().callback_map.items() if "setup-samples-table" in key)
    table, count = draw({"samples": _samples()}, None)
    assert {i["table"] for i, _ in _cells(table, "sample-host")} == {"setup"} and count == "3 selected / 3 total"
