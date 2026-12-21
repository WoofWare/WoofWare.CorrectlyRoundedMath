# Each mode: the program it compiles, any extra compiler flags, and the shell command that runs it as `./probe`.
# `../run.nix` builds and runs one; see `../README.md`.
{
  special = {
    src = "probe.c";
    cflags = "";
    run = "./probe special";
  };
  float = {
    src = "probe.c";
    cflags = "";
    run = "./probe float 8";
  };
  hard = {
    src = "probe.c";
    cflags = "";
    run = "./probe hard 8 26";
  };
  hard24 = {
    src = "probe.c";
    cflags = "";
    run = "./probe hard 8 24 39000000 41200000";
  };
  thresholds = {
    src = "probe.c";
    cflags = "";
    run = "./probe thresholds";
  };
}
