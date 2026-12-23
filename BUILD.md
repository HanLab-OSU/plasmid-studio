# Building Plasmid Studio for Linux, Windows and macOS

One source tree builds all three. Everything it uses (eframe/egui for the
window, rfd for the system file dialog, image for PNG saving) ships on all
three systems, and the places that differ — where "home" is, which bold
typeface exists, which thread the file panel must run on — are handled in the
code.

You need [Rust](https://rustup.rs) (1.75 or newer). Then, in this folder:

    cargo run --release

## Linux

    cargo build --release
    ./target/release/plasmid_studio

The binary needs the usual desktop libraries (X11 or Wayland, and OpenGL),
which every desktop install already has.

## Windows

Build **on a Windows machine** — that is the simple, reliable route:

    cargo build --release
    target\release\plasmid_studio.exe

The .exe is self-contained and opens without a console window. To hand it to
someone, run the helper instead, in PowerShell:

    packaging\make-windows.ps1

It builds the .exe and makes `dist\plasmid-studio-<version>-windows-x64.zip`,
plus an installer when Inno Setup is installed (see below). It also keeps
your user folder and this folder's path out of the .exe.

Cross-building from Linux also works if you prefer:

    rustup target add x86_64-pc-windows-gnu
    sudo apt install mingw-w64            # or your distribution's package
    cargo build --release --target x86_64-pc-windows-gnu

## macOS

Build **on a Mac** (Apple's toolchain cannot legally be used from Linux):

    cargo build --release
    ./target/release/plasmid_studio

For a double-clickable app, run the helper next to this file:

    packaging/macos-bundle.sh

It builds the app and makes `dist/plasmid-studio-<version>-macos.dmg`, which
you can open and drag into Applications. It also keeps your home folder and
this folder's path out of the program. To make one app that runs natively on
both Intel and Apple-silicon Macs, install both Mac targets once; the helper
then builds for both and joins them:

    rustup target add x86_64-apple-darwin aarch64-apple-darwin

macOS will warn the first time that the app is from an unidentified
developer; right-click it and choose Open, or sign it with an Apple Developer
ID if you want to pass it around freely.

## Release builds

`packaging/release.sh` builds the release binary, runs the tests and then
packages whatever this machine can package, into `dist/`:

| machine | what lands in `dist/` |
| --- | --- |
| Linux | `plasmid-studio_<version>_<arch>.deb` (menu entry, icon, AppStream entry) and a `.tar.gz` that needs no installing |
| Windows | `plasmid-studio-<version>-windows-x64.zip`, plus `…-windows-setup.exe` when [Inno Setup 6](https://jrsoftware.org/isinfo.php) is installed |
| macOS | `Plasmid Studio.app` and `plasmid-studio-<version>-macos.dmg` (drag-to-Applications image, ad-hoc signed) |

The installers only need the tools named on their own page below: `dpkg-deb`
(part of dpkg) for the .deb, Inno Setup's `iscc` for the Windows installer,
`iconutil`/`hdiutil` (both built into macOS) for the disk image. Everything
they install is the same release binary, from the same source.

To cross-build the Windows .exe from Linux, install `mingw-w64` and add the
target; `packaging/release.sh` picks it up automatically:

    rustup target add x86_64-pc-windows-gnu
    sudo apt install mingw-w64

The version number in every file name comes from `[package] version` in
`Cargo.toml` — bump it there, and the About dialog, the .deb, the installer
and the Info.plist follow.

The artwork in `packaging/icons/` and the window icon the program sets for
itself are drawn for this project; nothing was taken from any other program.

## Building all three at once

`.github/workflows/release.yml` builds Linux, Windows and macOS packages on
GitHub's own machines in parallel:

- push a version tag (`git tag v1.0.1 && git push origin v1.0.1`), and the
  .deb, .tar.gz, Windows .zip and setup.exe and macOS .dmg are attached to
  that release, with a `SHA256SUMS` file. Each package is also attached a
  second time without the version in its name (`plasmid-studio-macos.dmg`,
  …), which is what the README's
  `releases/latest/download/…` links point to;
- or open the repository's **Actions** tab, choose **Release builds** and
  **Run workflow**: give a tag to attach the packages to that release, or leave
  it empty to only build (the packages are then under the run's Artifacts).

The Linux packages are built on Ubuntu 22.04 so they run on 22.04 and newer;
the macOS app runs natively on both Intel and Apple-silicon Macs.

## Checking a build

    cargo test
    cargo run -- --screenshot shot.png

The second line starts the window, draws it and saves a picture, which is a
quick way to confirm graphics work on a new machine.
