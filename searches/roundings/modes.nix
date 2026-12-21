# Each mode: the program it compiles, any extra compiler flags, and the shell command that runs it as `./probe`.
# `../run.nix` builds and runs one; see `../README.md`.
{
  all = {
    src = "probe.c";
    cflags = "";
    run = "./probe 1";
  };
}
