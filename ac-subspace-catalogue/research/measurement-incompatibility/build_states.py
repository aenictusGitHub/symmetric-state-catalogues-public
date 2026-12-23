"""Generate exact state records for the two constellations and the 12-qubit plane."""

import json
from pathlib import Path

from sympy import eye, latex, simplify, sqrt, trace

from verify import dicke_amplitudes, reduction, sector_from_purities, verify_constellations


HERE = Path(__file__).resolve().parent
PAPER = "https://arxiv.org/abs/2612.36545v1"
PAGE = "../ac-subspace-catalogue/research/measurement-incompatibility/index.html"
STATE_PAGE = "../anticoherent-state-catalogue/index.html"
SUBSPACE_PAGE = "../ac-subspace-catalogue/index.html"
PLANE_ID = "molien-tetrahedral-n12-d2-t2"
PLANE = f"{SUBSPACE_PAGE}#n=12&t=2&subspace={PLANE_ID}"
SOURCE = {
    "id": "nechita-laurent-2026",
    "title": "Most incompatible dichotomic qubit measurements: four and six settings via the cut polytope and the elliptope",
    "shortTitle": "Nechita and Laurent · arXiv:2612.36545",
    "authors": "Ion Nechita and Monique Laurent",
    "year": 2026,
    "url": PAPER,
    "notes": "Theorems A and B give the sharp measurement thresholds and optimal axes. The catalogue proves the six-setting uniqueness claim using the active facets of the cut polytope.",
}


def state_link(n, order, state_id):
    return f"{STATE_PAGE}#n={n}&t={order}&state={state_id}"


def build_state(n, order, state_id, name, terms, formula, polynomial, references, notes):
    amplitudes = dicke_amplitudes(n, terms)
    next_marginal = reduction(amplitudes, order + 1)
    diagonal_delta = next_marginal[0, 0] - 1 / eye(order + 2).trace()
    assert diagonal_delta != 0
    reductions = []
    for t in range(1, order + 2):
        marginal = reduction(amplitudes, t)
        delta = marginal - eye(t + 1) / (t + 1)
        assert (delta.is_zero_matrix is True) == (t <= order)
        reductions.append({
            "t": t,
            "identityVerified": t <= order,
            "frobeniusDistanceSquared": str(simplify(trace(delta.H * delta))),
            "purity": str(simplify(trace(marginal**2))),
        })
    return {
        "id": state_id,
        "n": n,
        "achievedOrder": order,
        "witnessesOrders": list(range(1, order + 1)),
        "label": name,
        "status": "proven-existence",
        "stateLatex": formula,
        "polynomialLatex": polynomial,
        "support": sorted(terms),
        "exactCoefficients": [str(value) for value in amplitudes],
        "coefficients": [[float(value), 0.0] for value in amplitudes],
        "normalization": "Exact normalization in the Dicke basis.",
        "coefficientConvention": "Normalized Dicke basis with r excitations.",
        "provenance": "Majorana state from the Bloch axes of Nechita and Laurent.",
        "notes": notes,
        "references": references,
        "verification": {
            "method": "Exact normalized Dicke reductions.",
            "exactAC": True,
            "exactNormalization": True,
            "reductions": reductions,
            "nextOrderWitness": {
                "order": order + 1,
                "row": 0,
                "column": 0,
                "differenceLatex": latex(diagonal_delta),
            },
        },
    }


def reference(title, url):
    return {"title": title, "url": url}


def build():
    verify_constellations()
    paper = reference("Nechita and Laurent · arXiv:2612.36545v1", PAPER)
    hexagon = build_state(
        8, 1, "ac-n8-hexagonal-bipyramid", "Hexagonal bipyramid",
        {1: sqrt(2)/2, 7: sqrt(2)/2},
        r"\frac{|D_{8}^{(1)}\rangle+|D_{8}^{(7)}\rangle}{\sqrt{2}}",
        r"XY(X^6+Y^6)",
        [paper, reference("From four measurement axes to eight Majorana points", PAGE + "#hexagonal-bipyramid"),
         reference("Three-dimensional 1-AC subspace",
                   SUBSPACE_PAGE + "#n=8&t=1&subspace=acliege-%CE%A0_8_3_1")],
        "The three coplanar axes and their normal give a regular equatorial hexagon with two poles. The optimal measurement compatibility degree is 2/√13.",
    )
    cuboctahedron = build_state(
        12, 3, "ac-n12-cuboctahedron", "Cuboctahedron",
        {0: sqrt(10)/8, 4: -sqrt(22)/8, 8: -sqrt(22)/8, 12: sqrt(10)/8},
        r"\frac{\sqrt{10}(|D_{12}^{(0)}\rangle+|D_{12}^{(12)}\rangle)-\sqrt{22}(|D_{12}^{(4)}\rangle+|D_{12}^{(8)}\rangle)}{8}",
        r"X^{12}-33X^8Y^4-33X^4Y^8+Y^{12}",
        [paper, reference("Uniqueness of the six-measurement optimum", PAGE + "#six-settings"),
         reference("Tetrahedral 2-AC plane", PLANE)],
        "The twelve vertices are the two directions of each tetrahedral edge axis. This exact 3-AC state and an aligned doubled octahedron span the tetrahedral 2-AC plane.",
    )

    # The orientation of the central minus sign aligns the two Majorana forms.
    doubled = dicke_amplitudes(12, {2: sqrt(7)/4, 6: -sqrt(2)/4, 10: sqrt(7)/4})
    plane = {
        "id": PLANE_ID,
        "exactCoefficients": [cuboctahedron["exactCoefficients"], list(map(str, doubled))],
        "basisNames": ["Cuboctahedron", "Doubled octahedron"],
    }
    extrema = []
    for state, purity_order, sector_order in [(hexagon, 1, 1), (cuboctahedron, 3, 2)]:
        n = state["n"]
        amplitudes = dicke_amplitudes(n, {
            r: simplify(state["exactCoefficients"][r]) for r in state["support"]
        })
        extrema.append({
            "stateId": state["id"],
            "n": n,
            "purityOrder": purity_order,
            "purity": str(trace(reduction(amplitudes, purity_order)**2)),
            "sectorOrder": sector_order,
            "sector": str(sector_from_purities(amplitudes, sector_order)),
        })
    (HERE / "states.json").write_text(json.dumps({
        "source": SOURCE, "states": [hexagon, cuboctahedron], "plane": plane, "extrema": extrema,
    }, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    build()
