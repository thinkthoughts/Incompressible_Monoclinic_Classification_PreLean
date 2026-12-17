#!/usr/bin/env bash
set -euo pipefail
pin=d322cf2008a82a2f6953c41ac0542be064e71009
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
git init -q "$tmp"
git -C "$tmp" fetch -q --depth=1 --filter=blob:none https://github.com/thinkthoughts/Ericksen_Classification.git "$pin"
git -C "$tmp" show "$pin:paper/Universal_Deformations.pdf" > "$tmp/import.pdf"
cd "$tmp"
echo '76f75b69257bdc3b878538a48830ebb1684445502279cebb188b507eaa7bddfc  import.pdf' | sha256sum -c -
pdftotext -layout import.pdf import.txt
for target in 'Definition 9.1 (Local universality)' 'Theorem 9.4 (Six sufficient and necessary tests)' 'Theorem 10.1 (Local classification)' 'Table 11: The local families'; do
    grep -Fq "$target" import.txt
done
echo 'PASS external citation identity and statement headings'
