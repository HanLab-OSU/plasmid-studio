#!/bin/sh
# Make the Linux installers from the release binary: a .deb and a plain
# .tar.gz that needs no installing. Run from the app/ folder:
#
#     cargo build --release && packaging/make-deb.sh
set -eu

here=$(cd "$(dirname "$0")/.." && pwd)
bin="$here/target/release/plasmid_studio"
out="$here/dist"
stage="$out/stage"
ver=$(sed -n 's/^version = "\(.*\)"/\1/p' "$here/Cargo.toml" | head -1)
arch=$(dpkg --print-architecture 2>/dev/null || echo amd64)

if [ ! -x "$bin" ]; then
    echo "Build it first:  cargo build --release" >&2
    exit 1
fi

rm -rf "$stage"
mkdir -p "$out" "$stage/DEBIAN" "$stage/usr/bin" "$stage/usr/share/applications" \
    "$stage/usr/share/metainfo" "$stage/usr/share/doc/plasmid-studio"

cp "$bin" "$stage/usr/bin/plasmid_studio"
chmod 755 "$stage/usr/bin/plasmid_studio"
cp "$here/packaging/linux/plasmid-studio.desktop" "$stage/usr/share/applications/"
cp "$here/packaging/linux/plasmid-studio.appdata.xml" "$stage/usr/share/metainfo/"
cp "$here/BUILD.md" "$stage/usr/share/doc/plasmid-studio/README"
for s in 16 24 32 48 64 128 256 512; do
    d="$stage/usr/share/icons/hicolor/${s}x${s}/apps"
    mkdir -p "$d"
    cp "$here/packaging/icons/plasmid-studio-$s.png" "$d/plasmid-studio.png"
done
cp "$here/packaging/linux/postinst" "$here/packaging/linux/postrm" "$stage/DEBIAN/"
chmod 755 "$stage/DEBIAN/postinst" "$stage/DEBIAN/postrm"

size=$(du -sk "$stage" | cut -f1)
sed -e "s/@VERSION@/$ver/" -e "s/@ARCH@/$arch/" -e "s/@SIZE@/$size/" \
    "$here/packaging/linux/control" > "$stage/DEBIAN/control"

tar -czf "$out/plasmid-studio-$ver-linux-$arch.tar.gz" -C "$stage" usr
pkg="plasmid-studio_${ver}_${arch}"
dpkg-deb --build --root-owner-group "$stage" "$out/$pkg.deb"
rm -rf "$stage"

echo "built:"
ls -1 "$out/$pkg.deb" "$out/plasmid-studio-$ver-linux-$arch.tar.gz"
