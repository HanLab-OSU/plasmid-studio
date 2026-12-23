#!/bin/sh
# Build the release binary and package it as far as this machine allows:
# a .deb and .tar.gz on Linux, a .zip on Windows, an .app and .dmg on macOS.
# Run from the app/ folder:
#
#     packaging/release.sh
set -eu

here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
ver=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
mkdir -p dist

# Keep the builder's folders out of the release binaries. Rust records source
# paths for panic messages, so without this the binaries contain the home
# folder (from ~/.cargo) and the full path of this checkout. Each path is
# rewritten to a neutral one. Cargo's encoded form, with \037 between flags,
# copes with spaces in a path. Any RUSTFLAGS you set yourself are kept.
us=$(printf '\037')
remap="--remap-path-prefix=${CARGO_HOME:-$HOME/.cargo}=/cargo"
remap="$remap$us--remap-path-prefix=${RUSTUP_HOME:-$HOME/.rustup}=/rustup"
remap="$remap$us--remap-path-prefix=$here=/build"
if [ -n "${RUSTFLAGS:-}" ]; then
    for f in $RUSTFLAGS; do remap="$remap$us$f"; done
fi
CARGO_ENCODED_RUSTFLAGS="$remap"
export CARGO_ENCODED_RUSTFLAGS
unset RUSTFLAGS

cargo build --release

case "$(uname -s)" in
    Linux)
        packaging/make-deb.sh
        # Windows too, if the cross toolchain is installed
        if command -v x86_64-w64-mingw32-gcc >/dev/null 2>&1 &&
           rustup target list --installed 2>/dev/null | grep -q windows-gnu; then
            cargo build --release --target x86_64-pc-windows-gnu
            rm -f "dist/plasmid-studio-$ver-windows-x64.zip"
            zip -j "dist/plasmid-studio-$ver-windows-x64.zip" \
                target/x86_64-pc-windows-gnu/release/plasmid_studio.exe \
                packaging/icons/plasmid-studio.ico BUILD.md
        else
            echo "no mingw-w64 here: build the Windows .exe on a Windows machine" \
                 "(packaging\\make-windows.ps1)"
        fi
        ;;
    Darwin)
        packaging/macos-bundle.sh
        ;;
    MINGW*|MSYS*|CYGWIN*)
        powershell -ExecutionPolicy Bypass -File packaging/make-windows.ps1
        ;;
    *)
        echo "no packaging recipe for $(uname -s); the binary is in target/release/" >&2
        ;;
esac

echo
echo "release files:"
ls -1 dist
