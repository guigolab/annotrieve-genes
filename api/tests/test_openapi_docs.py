"""The published API docs: every operation and parameter is described, and the examples work."""
from __future__ import annotations

from main import create_app
from tests.test_presence_api import presence_client  # noqa: F401


def _operations():
    for path, item in create_app().openapi()["paths"].items():
        for method, op in item.items():
            yield method.upper(), path, op


def test_every_operation_and_parameter_is_described() -> None:
    gaps = []
    for method, path, op in _operations():
        where = f"{method} {path}"
        if not op.get("description"):
            gaps.append(f"{where}: no description")
        if "``" in op.get("description", ""):
            gaps.append(f"{where}: RST double backticks")
        summary = op.get("summary", "")
        if summary.startswith(("Get ", "Post ")) and summary.istitle():   # made from the function name
            gaps.append(f"{where}: summary made from the function name")
        gaps += [f"{where}: parameter {p['name']} has no description"
                 for p in op.get("parameters", []) if not p.get("description")]
    assert not gaps, "\n".join(gaps)


def test_the_internal_health_route_is_not_in_the_docs() -> None:
    assert "/health" not in create_app().openapi()["paths"]


def test_the_examples_of_the_docs_work(presence_client) -> None:  # noqa: F811
    client, _ = presence_client
    spec = create_app().openapi()
    [names] = [p["schema"]["examples"] for p in spec["paths"]["/hits"]["get"]["parameters"] if p["name"] == "names"]
    assert client.get("/hits", params={"names": names[0]}).status_code == 200
