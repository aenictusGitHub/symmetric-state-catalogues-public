"""Attach exact alternate minimizers to the sector and purity catalogues."""

import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from fractions import Fraction


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def read_js(path):
    return json.loads(path.read_text().split("=", 1)[1].strip().removesuffix(";"))


def write_js(path, variable, data):
    path.write_text(f"window.{variable} = " + json.dumps(
        data, ensure_ascii=False, separators=(",", ":")
    ) + ";\n")


def update_versions(package):
    page = package / "index.html"
    html = page.read_text()
    for name in ("data/catalogue.js", "data/majorana.js", "app.js"):
        digest = hashlib.sha256((package / name).read_bytes()).hexdigest()[:12]
        html, count = re.subn(f'"{re.escape(name)}(?:\\?v=[0-9a-f]+)?"', f'"{name}?v={digest}"', html)
        assert count, name
    page.write_text(html)


def link(package, measure, source_data, pure_geometry):
    json_path = package / "data/catalogue.json"
    catalogue_js = package / "data/catalogue.js"
    is_sector = measure == "sector"
    catalogue = json.loads(json_path.read_text()) if is_sector else read_js(catalogue_js)
    proof_path = "../ac-subspace-catalogue/research/measurement-incompatibility/index.html"
    geometry_path = package / "data/majorana.js"
    geometry_json = package / "data/majorana.json"
    geometry = json.loads(geometry_json.read_text()) if geometry_json.is_file() else read_js(geometry_path)
    by_id = {state["id"]: state for state in source_data["states"]}
    paper = source_data["source"].copy()
    if not any(item["id"] == paper["id"] for item in catalogue["sources"]):
        catalogue["sources"].append(paper)

    for result in source_data["extrema"]:
        state = by_id[result["stateId"]]
        n, k = state["n"], result[measure + "Order"]
        entry = next(item for item in catalogue["entries"]
                     if (item["n"], item["k"], item["mode"]) == (n, k, "min"))
        assert entry["status"] == "proven" and float(Fraction(result[measure])) == entry["numericValue"]
        section = "#hexagonal-bipyramid" if n == 8 else "#cuboctahedron"
        alternate = {
            "id": state["id"],
            "label": state["label"],
            "stateLatex": state["stateLatex"],
            "value": result[measure],
            "coefficients": state["coefficients"],
            "stateUrl": f"../anticoherent-state-catalogue/index.html#n={n}&t={state['achievedOrder']}&state={state['id']}",
            "proofUrl": proof_path + section,
        }
        alternates = [x for x in entry.get("alternateMinimizers", []) if x["id"] != state["id"]]
        entry["alternateMinimizers"] = [*alternates, alternate]
        references = [x for x in entry["references"] if x.get("sourceId") != paper["id"]]
        entry["references"] = [*references, {"sourceId": paper["id"],
            "location": "Measurement axes of the alternate Majorana minimizer"}]
        geometry["records"][state["id"]] = {
            **pure_geometry[state["id"]], "label": state["label"],
            "evidence": "Exact alternate minimizer. The Majorana points come from the measurement axes of Nechita and Laurent.",
        }

    if is_sector:
        json_path.write_text(json.dumps(catalogue, ensure_ascii=False, indent=2) + "\n")
        subprocess.run([sys.executable, str(package / "scripts/build_data.py")], check=True)
        geometry["catalogueSHA256"] = hashlib.sha256(json_path.read_bytes()).hexdigest()
    else:
        write_js(catalogue_js, "SECTOR_CATALOGUE", catalogue)

    # The validation block counts the main table representatives.
    # Alternate constellations are indexed separately.
    alternate_ids = [record["stateId"] for record in source_data["extrema"]]
    geometry["alternateRecordIds"] = alternate_ids
    if geometry_json.is_file():
        geometry_json.write_text(json.dumps(geometry, ensure_ascii=False, indent=2) + "\n")
    write_js(geometry_path, "MAJORANA_DATA", geometry)
    update_versions(package)


if __name__ == "__main__":
    data = json.loads((HERE / "states.json").read_text())
    pure = json.loads((ROOT / "anticoherent-state-catalogue/data/majorana.json").read_text())["records"]
    for folder, measure in [("symmetric-sector-catalogue", "sector"), ("reduced-purity-catalogue", "purity")]:
        link(ROOT / folder, measure, data, pure)
