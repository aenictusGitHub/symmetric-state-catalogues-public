# Symmetric-state research catalogues

[Open the catalogues](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/).

- [Sector lengths](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/symmetric-sector-catalogue/)
- [Sector-length sets, N=3–6](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/sector-length-sets/)
- [Anticoherent states](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/anticoherent-state-catalogue/)
- [Anticoherent subspaces](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/ac-subspace-catalogue/)
- [Majorana degeneracy](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/majorana-degeneracy-catalogue/)
- [Reduced purities](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/reduced-purity-catalogue/)
- [Reduced-purity sets, N=2–5](https://aenictusGitHub.github.io/symmetric-state-catalogues-public/reduced-purity-sets/)

The catalogues distinguish proved results, exact attained candidates, numerical examples and unresolved bounds. Consult each entry's sources and certificates for the scope of its claims.

## Bounds from permutation-invariant codes

We use [van Meer, Visnevskyi, Bond, Minář, Ozols and Safavi-Naini, *Optimal bounds on permutation-invariant quantum error-correcting codes*, arXiv:2612.19024v1](https://arxiv.org/abs/2612.19024v1) for the deletion criterion, strict Casimir bound, pure-state identity and spin-weight transform.

The [two rank-two exclusions](ac-subspace-catalogue/research/pi-codes/proof.pdf) and [two-copy bounds for 31–100 qubits](anticoherent-state-catalogue/research/casimir/index.html) were derived for these catalogues. They include exact verification files. The definitions in the [sector](symmetric-sector-catalogue/index.html#definitions) and [purity](reduced-purity-catalogue/index.html#definitions) catalogues give complementary consistency checks.

## Exact AC subspace maxima

The [extension to higher orders](ac-subspace-catalogue/README.md#extended-bounds-and-exact-lines)
establishes 85 additional positive maxima of dimension one. It includes
25 new exclusions of AC planes. It also proves maximum pure-state orders
7 and 8 for 32 and 36 qubits respectively. The optional [dimension graphs](ac-subspace-catalogue/README.md#dimension-plots)
compare the recorded values with constructive lower bounds and 14 upper bounds.

The earlier MacWilliams calculation gave 31 additional exact dimensions, and
the pure-state catalogue added 29 certified algebraic witnesses. The
[proof, certificates and verification scripts](ac-subspace-catalogue/research/macwilliams-maxima/README.md)
document the attaining bases and the upper bounds. The plane exclusions
combine the spin-tensor MacWilliams transform with the positivity of
time-reversal weights. [van Meer et al., equation (77)](https://arxiv.org/pdf/2612.19024v1#page=24)

## Viewing locally

Clone or download this repository, then open `index.html` in a browser. Alternatively run `python3 -m http.server 8000` from the repository directory and visit `http://localhost:8000`.

## Publication

GitHub Actions builds and deploys the catalogues and the sector-length atlas to GitHub Pages. Full research files and exact certificates remain in this repository. To keep the published site within GitHub Pages' size limit, research downloads larger than 10 MiB are served from the corresponding commit on GitHub rather than duplicated in the site. The build rewrites their download links automatically. Runtime scripts and styles for the interactive atlas remain on GitHub Pages.

Run `python3 scripts/build_site.py` to generate `_site`. No scientific data is changed by the build.
