#!/bin/sh
# Build the release binary, wrap it in a double-clickable macOS application
# bundle and put that in a disk image. Run on a Mac, from the app/ folder:
#
#     packaging/macos-bundle.sh
#
# With both Mac targets installed (rustup target add x86_64-apple-darwin
# aarch64-apple-darwin) the app runs natively on Intel and Apple silicon;
# otherwise it is built for this Mac's own chip.
set -eu

here=$(cd "$(dirname "$0")/.." && pwd)
name="Plasmid Studio"
ver=$(sed -n 's/^version = "\(.*\)"/\1/p' "$here/Cargo.toml" | head -1)
app="$here/dist/$name.app"
dmg="$here/dist/plasmid-studio-$ver-macos.dmg"

# rewrite this machine's paths out of the binary (see clean-paths.sh)
. "$here/packaging/clean-paths.sh"
cd "$here"

targets=$(rustup target list --installed 2>/dev/null || true)
if printf '%s\n' "$targets" | grep -qx x86_64-apple-darwin &&
   printf '%s\n' "$targets" | grep -qx aarch64-apple-darwin; then
    cargo build --release --target x86_64-apple-darwin
    cargo build --release --target aarch64-apple-darwin
    bin="$here/target/universal/plasmid_studio"
    mkdir -p "$here/target/universal"
    lipo -create -output "$bin" \
        "$here/target/x86_64-apple-darwin/release/plasmid_studio" \
        "$here/target/aarch64-apple-darwin/release/plasmid_studio"
    echo "built for Intel and Apple silicon"
else
    cargo build --release
    bin="$here/target/release/plasmid_studio"
    echo "built for this Mac's chip only (add both Mac targets for a universal app)"
fi

rm -rf "$app"
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources" "$here/dist"
cp "$bin" "$app/Contents/MacOS/plasmid_studio"

# the icon set the desktop shows: PNGs in, single .icns out
if command -v iconutil >/dev/null 2>&1; then
    set="$app/Contents/Resources/icon.iconset"
    mkdir -p "$set"
    for s in 16 32 64 128 256 512; do
        cp "$here/packaging/icons/plasmid-studio-$s.png" "$set/icon_${s}x${s}.png"
        d=$((s * 2))
        [ -f "$here/packaging/icons/plasmid-studio-$d.png" ] &&
            cp "$here/packaging/icons/plasmid-studio-$d.png" "$set/icon_${s}x${s}@2x.png"
    done
    iconutil -c icns "$set" -o "$app/Contents/Resources/icon.icns"
    rm -rf "$set"
fi

cat > "$app/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN"
 "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key>              <string>Plasmid Studio</string>
    <key>CFBundleDisplayName</key>       <string>Plasmid Studio</string>
    <key>CFBundleIdentifier</key>        <string>local.plasmid-studio</string>
    <key>CFBundleVersion</key>           <string>$ver</string>
    <key>CFBundleShortVersionString</key><string>$ver</string>
    <key>CFBundleExecutable</key>        <string>plasmid_studio</string>
    <key>CFBundleIconFile</key>          <string>icon.icns</string>
    <key>CFBundlePackageType</key>       <string>APPL</string>
    <key>LSMinimumSystemVersion</key>    <string>10.15</string>
    <key>NSHighResolutionCapable</key>   <true/>
    <key>CFBundleDocumentTypes</key>
    <array>
        <dict>
            <key>CFBundleTypeName</key>  <string>Sequence file</string>
            <key>CFBundleTypeRole</key>  <string>Editor</string>
            <key>LSItemContentTypes</key><array><string>public.data</string></array>
            <key>CFBundleTypeExtensions</key>
            <array>
                <string>dna</string><string>gb</string><string>gbk</string>
                <string>genbank</string><string>fa</string><string>fasta</string>
                <string>fas</string><string>fna</string><string>seq</string>
            </array>
        </dict>
    </array>
</dict>
</plist>
PLIST

# an ad-hoc signature keeps Gatekeeper from refusing to open it at all; for a
# build you hand to other people, sign it with your own Apple Developer ID
codesign --force --deep --sign - "$app" 2>/dev/null ||
    echo "codesign skipped; right-click the app and choose Open the first time"

# a disk image with the app and a shortcut to the Applications folder
rm -f "$dmg"
stage="$here/dist/dmg-staging"
rm -rf "$stage"
mkdir -p "$stage"
mv "$app" "$stage/"
ln -s /Applications "$stage/Applications"
if command -v hdiutil >/dev/null 2>&1; then
    hdiutil create -volname "Plasmid Studio" -srcfolder "$stage" -ov -format UDZO "$dmg"
else
    mv "$stage/$name.app" "$here/dist/"
    echo "hdiutil not found: left the .app bundle in dist/ instead"
fi
rm -rf "$stage"

echo "built:"
ls -1 "$dmg" 2>/dev/null || ls -1 "$here/dist/$name.app"
echo "Open the disk image and drag the app into Applications."
