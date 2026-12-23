# Plasmid Studio

A desktop workbench for plasmid maps, sequences and cloning, written in Rust.

![Plasmid map view](shots/map.png)

## Features

- Circular and linear plasmid maps with features, primers and restriction sites
- Sequence view with complement, translation, enzyme and feature tracks; edit in place with undo
- Restriction enzyme browser (753 enzymes from REBASE)
- Feature and primer editing, ORF finder, PCR, cloning, virtual gel and alignment tools
- Opens GenBank, FASTA, plain text and SnapGene `.dna` files; saves GenBank, FASTA or a project file

## Build and run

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
