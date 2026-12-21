# Each mode: the program it compiles, any extra compiler flags, and the shell command that runs it as `./probe`.
# `../run.nix` builds and runs one; see `../README.md`.
{
  special = {
    src = "probe.c";
    cflags = "";
    run = "./probe special; GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4,-AVX2 ./probe special";
  };
  double = {
    src = "probe.c";
    cflags = "";
    run = "./probe double 4000000 12345; GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4,-AVX2 ./probe double 4000000 777";
  };
  float = {
    src = "probe.c";
    cflags = "";
    run = "./probe float 20000000 4242; GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4,-AVX2 ./probe float 20000000 99";
  };
  dround = {
    src = "probe.c";
    cflags = "";
    run = "./probe dround 50000000 31337";
  };
  forms = {
    src = "forms.c";
    cflags = "-O1 -mfma";
    run = "./probe";
  };
}
