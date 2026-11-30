#!/bin/sh
# Builds pd_explorer for the browser, as one file: index.html at the root of the repository.  The
# file holds the whole program, so it runs from any web host with no set-up, and also when opened
# from disk.
#
# Needs the wasm target (rustup target add wasm32-unknown-unknown).  The wasm-bindgen tool has to
# be the same version as the wasm-bindgen crate in Cargo.lock, so the first run builds a copy of
# it under target/.
set -eu
cd "$(dirname "$0")/.."

cargo build --release --target wasm32-unknown-unknown

version=$(awk '$0 == "name = \"wasm-bindgen\"" { getline; gsub(/[^0-9.]/, "", $3); print $3 }' Cargo.lock)
tools=target/web-tools
if [ "$("$tools/bin/wasm-bindgen" --version 2>/dev/null)" != "wasm-bindgen $version" ]; then
    cargo install wasm-bindgen-cli --version "$version" --locked --root "$tools"
fi

# The loader pd_explorer.js and the program pd_explorer_bg.wasm.  "no-modules" makes the loader a
# plain script, which a page from disk can run and a worker can be given as text.
out=target/web-page
"$tools/bin/wasm-bindgen" --target no-modules --remove-name-section --out-dir "$out" \
    target/wasm32-unknown-unknown/release/pd_explorer.wasm
base64 < "$out/pd_explorer_bg.wasm" | tr -d '\n' | fold -w 100 > "$out/pd_explorer_bg.base64"

awk -v loader="$out/pd_explorer.js" -v program="$out/pd_explorer_bg.base64" '
    $0 == "//GLUE" { while ((getline line < loader) > 0) print line; next }
    $0 == "//WASM" { while ((getline line < program) > 0) print line; next }
    { print }
' web/template.html > index.html
ls -l index.html
