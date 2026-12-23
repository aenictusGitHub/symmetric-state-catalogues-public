"""Add the measurement-axis witnesses to the all-simple Majorana partitions."""

import hashlib
import json
from pathlib import Path
import re

from sympy import latex, sympify


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def attach_degeneracy(data):
    measurement = json.loads((HERE / "states.json").read_text())
    source_dir = ROOT / "anticoherent-state-catalogue/data"
    pure = json.loads((source_dir / "catalogue.json").read_text())
    state_by_id = {st["id"]: st for st in pure["states"]}
    geometry = json.loads((source_dir / "majorana.json").read_text())["records"]
    new_ids = {witness["id"] for witness in measurement["states"]}
    existing = sum(state["id"] in new_ids for state in data["states"])
    data["states"] = [state for state in data["states"] if state["id"] not in new_ids]
    entries = {(entry["n"], tuple(entry["partition"])): entry for entry in data["entries"]}

    for witness in measurement["states"]:
        st = dict(state_by_id[witness["id"]])
        geo = geometry[st["id"]]
        assert geo["diagnostics"]["squareFreeFactorizationExact"] and geo["partition"] == [1] * st["n"]
        st.update(partition=geo["partition"], maxMultiplicity=1, distinctPoints=st["n"],
                  majoranaPoints=geo["points"],
                  coefficientLatex=[latex(sympify(c)) for c in st["exactCoefficients"]])
        st["verification"] = dict(st["verification"], exactMultiplicity=True,
            method="Exact Dicke reductions and square-free factorization of the homogeneous Majorana form.")
        st["references"] = [*st["references"], {
            "title": "Exact state in the AC catalogue",
            "url": f"../anticoherent-state-catalogue/index.html#n={st['n']}&t={st['achievedOrder']}&state={st['id']}",
        }]
        data["states"].append(st)
        entry = entries[st["n"], tuple(st["partition"])]
        assert entry["lower"] >= st["achievedOrder"]
        entry["stateIds"] = list(dict.fromkeys([*entry["stateIds"], st["id"]]))

    source = measurement["source"]
    if not any(item.get("id") == source["id"] for item in data["sources"]):
        data["sources"].append(source)
    for validation in (data["validation"], data["validation"].get("core")):
        if validation is None:
            continue
        validation["stateCount"] += len(new_ids) - existing
        validation["radicalStateCount"] += len(new_ids) - existing
        if "explicitStateCount" in validation:
            validation["explicitStateCount"] += len(new_ids) - existing
    return data


if __name__ == "__main__":
    package = ROOT / "majorana-degeneracy-catalogue"
    file = package / "data/catalogue.json"
    catalogue = json.loads(file.read_text())
    count = len(catalogue["states"])
    attach_degeneracy(catalogue)
    assert count <= len(catalogue["states"]) <= count + 2
    file.write_text(json.dumps(catalogue, ensure_ascii=False, indent=2) + "\n")
    js = package / "data/catalogue.js"
    js.write_text("window.MAJORANA_CATALOGUE=" + json.dumps(
        catalogue, ensure_ascii=False, separators=(",", ":")
    ) + ";\n")
    digest = hashlib.sha256(js.read_bytes()).hexdigest()[:12]
    page = package / "index.html"
    page.write_text(re.sub(r'data/catalogue\.js\?v=[0-9a-f]+',
                           f'data/catalogue.js?v={digest}', page.read_text()))
