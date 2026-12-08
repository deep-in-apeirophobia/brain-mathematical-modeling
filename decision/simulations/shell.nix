# Python environment for the simulations: `nix-shell --run "python run_all.py"`.
{ pkgs ? import (builtins.getFlake "nixpkgs") { } }:
pkgs.mkShell {
  packages = [
    (pkgs.python3.withPackages (ps: with ps; [ numpy scipy matplotlib ]))
  ];
}
