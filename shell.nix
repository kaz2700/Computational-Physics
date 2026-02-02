# shell.nix
with import <nixpkgs> {};

mkShell {
  buildInputs = [
    gfortran      # contains gfortran
    gnuplot
  ];
}
