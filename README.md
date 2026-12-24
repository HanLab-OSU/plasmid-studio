# Plasmid Studio

A desktop workbench for plasmid maps, sequences and cloning, written in Rust.

![Plasmid map view](shots/map.png)

## Features

- Circular and linear plasmid maps with features, primers and restriction sites
- Sequence view with complement, translation, enzyme and feature tracks; edit in place with undo
- Restriction enzyme browser (753 enzymes from REBASE)
- Feature and primer editing, ORF finder, PCR, cloning, virtual gel and alignment tools
- Opens GenBank, FASTA, plain text and SnapGene `.dna` files; saves GenBank, FASTA or a project file

## Download

Ready-to-run packages of the latest version (release notes and older versions
are on the [Releases page](https://github.com/HanLab-OSU/plasmid-studio/releases)):

| System | Download |
| --- | --- |
| Windows (64-bit) | [Installer (.exe)](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/plasmid-studio-windows-setup.exe) · [Portable (.zip)](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/plasmid-studio-windows-x64.zip) |
| macOS 10.15+ (Intel and Apple silicon) | [Disk image (.dmg)](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/plasmid-studio-macos.dmg) |
| Linux (Ubuntu 22.04+, Debian) | [Installer (.deb)](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/plasmid-studio_amd64.deb) · [No install (.tar.gz)](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/plasmid-studio-linux-amd64.tar.gz) |

The app isn't code-signed yet, so the first launch needs one extra step:

- **Windows:** if "Windows protected your PC" appears, choose **More info**, then **Run anyway**.
- **macOS:** after dragging Plasmid Studio into Applications, run this in a command line (Terminal) first:

  ```
  xattr -dr com.apple.quarantine "/Applications/Plasmid Studio.app"
  ```

- **Linux:** install the .deb with `sudo apt install ./plasmid-studio_amd64.deb`.

Checksums for every file are in
[SHA256SUMS](https://github.com/HanLab-OSU/plasmid-studio/releases/latest/download/SHA256SUMS).

## Build from source

You need [Rust](https://rustup.rs) 1.75 or newer.

    cargo run --release

Linux, Windows and macOS builds and packaging are described in [BUILD.md](BUILD.md).

## Credits

Restriction enzyme data comes from [REBASE](http://rebase.neb.com), the
Restriction Enzyme Database (Roberts RJ, Vincze T, Posfai J, Macelis D.
*Nucleic Acids Research*).

Plasmid Studio is an independent project and is not affiliated with or
endorsed by SnapGene or Dotmatics.

## License

[MIT](LICENSE)
