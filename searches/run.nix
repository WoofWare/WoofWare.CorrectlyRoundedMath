# Builds one mode of one search and runs it inside a Nix build, so that its output is a store path, and so that a
# Linux build (through a remote or emulated builder) measures that Linux's libm rather than the host's.
#
#   nix build -f searches/run.nix --argstr search sin --argstr mode hard --print-out-paths
#
# `search` names a directory here and `mode` an attribute of its `modes.nix`. `system` defaults to the host's.
# `nixpkgs` selects the C library a Linux build links: the default is glibc 2.44, and
# 50ab793786d9de88ee30ec4e4c24fb4236fc2674 (the final nixos-24.11) is glibc 2.40. On macOS the libm is the
# operating system's whichever is chosen. The output ends with a line giving the run's wall-clock seconds.
#
# Nix caches the output, so building a mode again returns the earlier run. The output is not deterministic (the
# workers' lines interleave differently, and the time differs), so `--rebuild` fails its check rather than run again;
# pass a new `--argstr fresh <anything>` instead, which changes the derivation.
#
# `-fno-builtin` keeps the compiler from replacing a measured call to the C library with an instruction, or from
# folding away a call whose answer it believes it knows, such as `sinf(-x)` given `sinf(x)`.
{
  search,
  mode,
  system ? builtins.currentSystem,
  nixpkgs ? "aa994752b26810444f71141fd14eb427c0748824",
  fresh ? "",
}: let
  pkgs = (builtins.getFlake "github:NixOS/nixpkgs/${nixpkgs}").legacyPackages.${system};
  dir = ./. + "/${search}";
  # The search's sources, without its recorded outputs: recording a run must not change the inputs of the runs.
  sources = builtins.path {
    name = "search-${search}-sources";
    path = dir;
    filter = path: type: baseNameOf path != "recorded";
  };
  modes = import (dir + "/modes.nix");
  m =
    if builtins.hasAttr mode modes
    then modes.${mode}
    else throw "searches/${search}/modes.nix has no mode ${mode}; it has ${builtins.concatStringsSep ", " (builtins.attrNames modes)}";
in
  pkgs.runCommandCC "search-${search}-${mode}" {
    buildInputs = [pkgs.mpfr pkgs.gmp];
    inherit fresh;
  } ''
    cp -r ${sources}/. .
    cp ${./args.h} args.h
    # -ffp-contract=off: on arm64 the compiler would otherwise fuse a multiply and an add into one fmadd, rounding once
    # where x86-64 rounds twice, so that the same seed drew different arguments on each.
    $CC -O2 -fno-builtin -ffp-contract=off ${m.cflags} -o probe ${m.src} -lmpfr -lgmp -lm
    start=$(date +%s)
    # Appending, so that each line a forked worker writes lands whole after the last, whichever process wrote that.
    : > $out
    (${m.run}) >> $out 2>&1
    echo "seconds $(( $(date +%s) - start ))" >> $out
  ''
