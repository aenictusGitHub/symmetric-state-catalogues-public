#!/bin/sh
# Regenerate the offline proof page from README.md.
set -eu
cd "$(dirname "$0")"
pandoc --standalone --from=markdown --to=html5 --mathml \
  --metadata lang=en \
  --metadata 'pagetitle=Qubit measurement incompatibility and the symmetric-state catalogues' \
  --output=index.html README.md
