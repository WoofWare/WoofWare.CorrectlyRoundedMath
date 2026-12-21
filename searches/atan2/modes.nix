# Each mode: the program it compiles, any extra compiler flags, and the shell command that runs it as `./probe`.
# `../run.nix` builds and runs one; see `../README.md`.
{
  special = {
    src = "probe.c";
    cflags = "";
    run = "./probe special";
  };
  double = {
    src = "probe.c";
    cflags = "";
    run = "./probe double 6000000 12345";
  };
  float = {
    src = "probe.c";
    cflags = "";
    run = "./probe float 8 500000000 777";
  };
  cfsearch = {
    src = "probe.c";
    cflags = "";
    run = "./probe cfsearch 8 20000 4242";
  };
}
