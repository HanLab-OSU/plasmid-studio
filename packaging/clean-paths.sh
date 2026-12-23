# Keep the builder's folders out of release binaries. Sourced (". file") by
# release.sh and macos-bundle.sh before they run cargo; needs $here set to
# the app folder. make-windows.ps1 does the same in PowerShell.
#
# Rust records source paths for panic messages, so without this the binaries
# contain the home folder (from ~/.cargo) and the full path of this checkout.
# Each path is rewritten to a neutral one. Cargo's encoded form, with \037
# between flags, copes with spaces in a path. Any RUSTFLAGS you set yourself
# are kept.

us=$(printf '\037')
remap="--remap-path-prefix=${CARGO_HOME:-$HOME/.cargo}=/cargo"
remap="$remap$us--remap-path-prefix=${RUSTUP_HOME:-$HOME/.rustup}=/rustup"
remap="$remap$us--remap-path-prefix=$here=/build"
if [ -n "${RUSTFLAGS:-}" ]; then
    for f in $RUSTFLAGS; do remap="$remap$us$f"; done
fi
CARGO_ENCODED_RUSTFLAGS="$remap"
export CARGO_ENCODED_RUSTFLAGS
unset RUSTFLAGS us remap f
