# Each mode: the program it compiles, any extra compiler flags, and the shell command that runs it as `./probe`.
# `../run.nix` builds and runs one; see `../README.md`.
{
  midpoints = {
    src = "probe.c";
    cflags = "";
    run = "./probe midpoints";
  };
  representable = {
    src = "probe.c";
    cflags = "";
    run = "./probe representable";
  };
  pairs = {
    src = "probe.c";
    cflags = "";
    run = "./probe pairs < pairs-input.txt";
  };
  "search-int" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search int 8";
  };
  "search-dyadic" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search dyadic 8";
  };
  "search-pow2" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search pow2 8";
  };
  "search-near1" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search near1 8 262144";
  };
  "search-inrange" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search inrange 8 40000000000";
  };
  "search-uniform" = {
    src = "probe.c";
    cflags = "";
    run = "./probe search uniform 8 20000000000";
  };
  "midpoints64-family" = {
    src = "midpoints64.c";
    cflags = "";
    run = "./probe family";
  };
  "midpoints64-classes" = {
    src = "midpoints64.c";
    cflags = "";
    run = "./probe classes";
  };
  "midpoints64-sweep" = {
    src = "midpoints64.c";
    cflags = "";
    run = "./probe sweep";
  };
  "midpoints64-negative" = {
    src = "midpoints64.c";
    cflags = "";
    run = "./probe negative";
  };
  "midpoints64-representable" = {
    src = "midpoints64.c";
    cflags = "";
    run = "./probe representable";
  };
}
