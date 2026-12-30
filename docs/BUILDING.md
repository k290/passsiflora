# Building Passiflora

Passiflora is a set of files that you add to the upstream source, plus a small patch.
Nothing of upstream is copied into this repository.

The quickest route is `build/fetch-upstream.sh` (step 1 below) and then `build/prepare-src.sh`: it copies the five upstream
files that are needed, applies `patches/passiflora.patch` and adds `src/` (set `UPSTREAM` to your checkout). The steps below
do the same by hand.  The release packages are built by a workflow (section 6).

## 1. Get the sources

```bash
git clone --filter=blob:none --no-checkout https://github.com/drivere/get-decics-numberfields upstream
cd upstream
git sparse-checkout init --cone
git sparse-checkout set GetDecicsSrc Test Pari/pari-2.8-1711-ge5c317c
git checkout 45da186                        # the commit Passiflora is built from
patch -p1 < ../passiflora/patches/passiflora.patch   # changes TgtMartinet.cpp/.h and GetDecics.cpp
cp ../passiflora/src/* GetDecicsSrc/
```

`Test/dataFiles` contains the 31 work units and their `.truth` outputs used for the tests.  Upstream's PARI directory also
holds a prebuilt `Olinux-x86_64/libpari.a`: delete the `O*` directories before building PARI, or the build scripts take it
for a finished build (on another system it does not link).

## 2. Libraries

* **PARI 2.8-1711** (static): `cd Pari/pari-2.8-1711-ge5c317c && ./Configure --static --with-gmp
  --without-readline && cd Olinux-x86_64 && make lib-sta`. On a recent distribution set
  `PERL5LIB=<pari>/src/desc` first (the old build scripts expect `.` in Perl's path) and have
  `bison` installed.
* **GMP**, **BOINC's application libraries** (`libboinc.a`, `libboinc_api.a`, and
  `libboinc_opencl.a` for the GPU build) and, for the GPU build, an OpenCL library and the
  Khronos OpenCL headers.
* **gfortran** for `pdfilter.f90`.  Checked: GCC 15.2 (Ubuntu, WSL) and GCC 16.2 (MSYS2 MinGW-w64) with
  `pdfilter_Test/arith_checks.sh` (the compiled reductions against exact models, all three flag sets); GCC 15.2 also with
  `pdfilter_Test/tiny_checks.sh` (the whole filter on complete sets of polynomials at tiny primes; Linux only).  The filter relies on
  gfortran reducing an out-of-range `int(x, kind)` modulo 2^k and on `shifta` being arithmetic (`docs/whitepaper.tex`,
  Section 4, "What the language must do"); with another compiler or version run those two scripts first.  At run time
  `pdf_init` checks the compiled arithmetic on known inputs and switches the filter off (every polynomial goes to the exact
  test) if it disagrees.

## 3. Compile (Linux)

Inside `GetDecicsSrc` (with an empty `config.h` next to the sources):

```bash
# the Fortran filter, twice: AVX2 and baseline; the C++ side picks one at run time (the AVX2 one when the CPU reports
# AVX2 and FMA).  The AVX2 object is compiled with -mavx2 only (not -march=x86-64-v3, which would also allow BMI1/2,
# LZCNT, MOVBE and F16C), so the run-time check covers every instruction set extension it may use.
gfortran -O3 -march=x86-64 -mavx2 -mno-popcnt -cpp -DPDF_MOD=pdfilter_v3 "-DPDF_INIT_NAME='pdf_init_v3'" \
         "-DPDF_FILTER_NAME='pdf_filter_v3'" -c pdfilter.f90 -o pdfilter_v3.o
gfortran -O3 -march=x86-64 -mtune=generic -cpp -DPDF_MOD=pdfilter_base "-DPDF_INIT_NAME='pdf_init_base'" \
         "-DPDF_FILTER_NAME='pdf_filter_base'" -c pdfilter.f90 -o pdfilter_base.o

INC="-I. -I$BOINC_INCLUDE -I$PARI/src/headers -I$PARI/Olinux-x86_64"
# upstream's exact test with -fwrapv: an int64 overflow in it wraps by definition (docs/TECHNICAL.md)
g++ -O3 -fwrapv $INC -DAPP_VERSION_CPU_STD -c polDiscTest_cpu.cpp
for f in TgtMartinet GetDecics; do g++ -O3 $INC -DAPP_VERSION_CPU_STD -c $f.cpp; done
g++ -O2 $INC -c nf_gpu_stub.cpp                      # CPU-only build (no OpenCL)

g++ -O3 -static -o GetDecics_cpu GetDecics.o TgtMartinet.o polDiscTest_cpu.o nf_gpu_stub.o \
    pdfilter_v3.o pdfilter_base.o libboinc_api.a libboinc.a -L$PARI/Olinux-x86_64 -l:libpari.a \
    -l:libgfortran.a -lquadmath -l:libgmp.a -lm -lpthread
```

Do **not** add `-march`, `-ffast-math` or FMA contraction to the C++ files: the enumeration
must evaluate its floating-point bounds exactly as upstream does.

CUDA kernel: `build/build-cuda-kernel.sh` compiles `src/nf_kernel.cu` with `nvcc --fmad=false` (CUDA 12.x, with a host
gcc <= 13; Ubuntu 22.04's gcc 11 works) and writes `src/nf_cuda_fatbin.h`; compile `nf_gpu_common.cpp` and
`nf_gpu_cuda.cpp` instead of the stub and link `-ldl` on Linux (nothing from CUDA is linked).  `nf_cuda_fatbin.h` and the
MUSA library (`build/build-musa.sh`) are built from `src/nf_kernel.h` and `src/nf_port_cuda.h`: rebuild them whenever
either changes (the OpenCL kernel is embedded as source by every GPU build and needs nothing extra).  The program checks at
start-up that the device code reads the prime table it builds (`NF_TABLE_FORMAT`, the kernel entry point `nf_enum_t2`): a CUDA
program with a fat binary left over from the floating-point kernel stops with a message, and a MUSA program (a CPU app
version to BOINC) refuses an older `libnf_musa.so` and runs on the CPU.

OpenCL GPU build: embed the kernel (`nf_enum_cl.h` is `R"NFCL(` + `nf_port_opencl.h` + `nf_kernel.h` + `)NFCL"`), compile
`nf_gpu_common.cpp` and `nf_gpu_opencl.cpp` instead of the stub, and link `libboinc_opencl.a` and `-lOpenCL` (everything else
static). The GPU programs use the system's C library and need at least the glibc they were linked against: releases build
them on Ubuntu 20.04 (glibc 2.31) with GCC 11 from Ubuntu's toolchain PPA (`ppa:ubuntu-toolchain-r/test`), and the newest
glibc functions they use are 2.29's `exp`, `log` and `pow`, so they run on glibc 2.29 or newer (Ubuntu 20.04, Debian 11 and
later). Ubuntu 20.04's `libboinc-app-dev` has only shared libraries, so the release
builds BOINC 7.20.7's with `PREFIX=dir build/build-boinc-libs.sh` and passes `BOINC=dir` to the build scripts (without it
they use Ubuntu's package). `build/build-linux-chroot-inner.sh` stops if a GPU program needs a newer glibc
than `MAX_GLIBC` (default 2.29); v0.6.1 and older were built on Ubuntu 22.04 and needed glibc 2.34.

## 3b. Other systems

* **Linux aarch64:** `build/build-linux-aarch64.sh`, run natively on an Ubuntu 20.04 arm64 machine or VM with GCC 11 (as
  for x86-64: the OpenCL program then needs glibc 2.29+).
* **32-bit systems:** not supported. The build stops at `TgtMartinet.h` with an error: on a 32-bit system upstream's
  code would cut 64-bit values to 32 bits where it hands them to GMP and to PARI, and lose fields. The comment above the
  check says what a 32-bit build would need. The armhf package was dropped for this reason in v0.7.1.
* **macOS:** `build/build-macos.sh` (Xcode tools, Homebrew gcc + gmp, BOINC's libraries, PARI built in place), run natively
  on an Apple-silicon or an Intel Mac; it builds for that machine's architecture (on Intel with the AVX2 and baseline filters,
  as on Linux). The release joins the two programs into one universal program:
  `lipo -create -output GetDecics_cpu <arm64 program> <x86_64 program>`.
  `PREFIX=<dir> build/build-boinc-libs.sh` builds BOINC's libraries (Homebrew's autoconf, automake and libtool, with
  libtool's `libexec/gnubin` on the `PATH`).
* **Android aarch64:** `build/android/`, steps 0 to 4, on x86-64 Linux with the Android NDK r27c. The NDK has no Fortran
  compiler: `0-gfortran.sh` builds one from GNU's sources (binutils and GCC 15.2, C and Fortran, as a cross compiler for
  `aarch64-linux-android` against the NDK's sysroot). It compiles `pdfilter.f90` and provides `libgfortran.a`; everything
  else is built with the NDK's clang (`1-gmp.sh`, `2-pari-configure.sh`, `3-pari-make.sh`, `4-app.sh`; BOINC's libraries
  with `HOST=aarch64-linux build/build-boinc-libs.sh`). `droidrun.sh` runs an Android program in Termux's Docker image,
  whose `/system` holds Android's C library: natively on arm64, through qemu-user on x86-64. PARI's `Configure` runs its
  test programs with it, and `build/test-suite-unix.sh` runs the work units with it.
* **FreeBSD x86-64:** `build/freebsd/build-freebsd.sh`, run inside FreeBSD 14 as root.
* **MUSA:** `build/build-musa.sh` inside the `mthreads/musa` container (Ubuntu 22.04); produces the program,
  `libnf_musa.so` and the vendor runtime.
* The package builder is `build/make-release.py`; tests: `build/test-suite-unix.sh` (any Unix).

## 4. Windows

MinGW-w64, cross-compiled from Linux or natively in MSYS2 (MINGW64 shell, packages `gcc`, `gcc-fortran`, `gmp`,
`opencl-headers`, `python`, plus `make`, `patch`, `bison`, `perl`, `git`). PARI's `Configure` runs small test programs, so
it must run where Windows programs can be executed, with two wrappers: one that drops the `.exe` suffix from the
compiler's output and one that strips CRLF from the test programs' output (otherwise PARI decides `sizeof(long) = 4`).
`build/build-pari-mingw.sh` writes both and builds PARI; `MINGW=1 build/build-boinc-libs.sh` builds BOINC's libraries with
BOINC's `lib/Makefile.mingw`; `build/build-windows-gpu.sh` builds the CPU, OpenCL and CUDA programs (it makes the import
library for `OpenCL.dll` with `dlltool -d OpenCL.def -l libOpenCL.a`). Each script takes its paths from the environment
(see its header); the defaults are the original author's machine.

The Windows programs must start on Windows Vista SP2 (x64), the oldest Windows a volunteer is known to run them on. Both
Windows build scripts end with `build/check-windows-imports.sh`, which fails if a program imports a Windows function not
listed in `build/windows-imports.txt`; Windows refuses to start a program that imports a function it lacks
(`STATUS_ENTRYPOINT_NOT_FOUND`). MSYS2's winpthreads 14.0.0.r777 (December 2026) imports two Windows 7 functions
(`GetProcessGroupAffinity`, `GetThreadGroupAffinity`), so v0.7.0 did not start on Vista; the release workflow installs
winpthreads 14.0.0.r426 instead, the version v0.6.2 was built with. If the check fails after an MSYS2 update, look up each
new function's minimum Windows version before adding it to the list.

## 6. Releases

`.github/workflows/release.yml` builds the release: pushing a tag `vX.Y.Z` runs the scripts above on GitHub's runners
(Linux x86-64 in an Ubuntu 20.04 container, Windows with MSYS2, Linux aarch64 natively in an Ubuntu 20.04 container, macOS on
Apple silicon and on Intel, Android cross-compiled on x86-64 and tested on an arm64
runner in Termux's Docker image, FreeBSD in a VM, MUSA in Moore Threads' container), runs the CPU programs on the work units
(all 31), joins the two macOS programs into one universal program (each half byte
for byte the one tested on its own runner), packages everything with `build/make-release.py` (version from the tag) and
makes a **draft** release. The gfortran for Android is kept in the runners' cache (rebuilt, about 15 minutes, when
`0-gfortran.sh` changes). One thing it does not do: test the GPU programs (the runners have no graphics card). Test the
draft's GPU packages on a card, then publish it.

## 5. Test

Run each work unit of `Test/dataFiles/*.dat` (copy it to `in` in an empty directory, run the
binary, compare `out` with the `wu_*.out.truth` file ignoring the "Elapsed Time" line):
`build/test-wu.sh` and `build/test-suite.sh` do that for Linux, `build/test-gpu-windows.ps1`
and `build/test-gpu-suite-windows.ps1` for the GPU on Windows.
