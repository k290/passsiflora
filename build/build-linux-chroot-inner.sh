# Builds PARI 2.8, then the CPU, OpenCL and CUDA programs.  Runs on Ubuntu 20.04 with GCC 11 (the release workflow's container,
# so the GPU programs need glibc 2.29+), or inside a chroot (build-linux-chroot.sh).
set -e
cd /root
if [ ! -f pari28/Olinux-x86_64/libpari.a ]; then
  rm -rf pari28 && cp -r /pk/pari28src pari28
  cd pari28 && rm -rf Olinux-x86_64
  ./Configure --static --with-gmp --without-readline > /root/pari_conf.log 2>&1
  export PERL5LIB=/root/pari28/src/desc:/root/pari28/src/desc/PARI
  cd Olinux-x86_64 && make -j8 lib-sta > /root/pari_make.log 2>&1
  cd /root
fi
ls -la /root/pari28/Olinux-x86_64/libpari.a
P=/root/pari28
mkdir -p /root/pkb && cd /root/pkb && rm -f *.o *.mod GetDecics_*
cp /pk/src/* .
: > config.h
python3 - <<'PY'
s = open('nf_port_opencl.h').read() + open('nf_kernel.h').read()
nl = chr(10)
open('nf_enum_cl.h', 'w').write('R"NFCL(' + nl + s + ')NFCL"' + nl)
PY
# BOINC: Ubuntu's libboinc-app-dev (22.04), or BOINC=dir as made by PREFIX=dir build-boinc-libs.sh (Ubuntu 20.04 ships no static ones)
if [ -n "$BOINC" ]; then BI=$BOINC/include/boinc; BL=$BOINC/lib; else BI=/usr/include/boinc; BL=/usr/lib/x86_64-linux-gnu; fi
INC="-I. -I$BI -I$P/src/headers -I$P/Olinux-x86_64"
gfortran -O3 -march=x86-64 -mavx2 -mno-popcnt -cpp -DPDF_MOD=pdfilter_v3 "-DPDF_INIT_NAME='pdf_init_v3'" "-DPDF_FILTER_NAME='pdf_filter_v3'" -c pdfilter.f90 -o pdfilter_v3.o
gfortran -O3 -march=x86-64 -mtune=generic -cpp -DPDF_MOD=pdfilter_base "-DPDF_INIT_NAME='pdf_init_base'" "-DPDF_FILTER_NAME='pdf_filter_base'" -c pdfilter.f90 -o pdfilter_base.o
# upstream's exact test with -fwrapv: an int64 overflow in it wraps by definition (docs/TECHNICAL.md)
g++ -O3 -fwrapv -w $INC -DAPP_VERSION_CPU_STD -c -o polDiscTest_cpu.o polDiscTest_cpu.cpp
for f in TgtMartinet GetDecics nf_fdtest; do g++ -O3 -w $INC -DAPP_VERSION_CPU_STD -c -o $f.o $f.cpp; done
g++ -O2 -w $INC -c nf_gpu_stub.cpp
g++ -O2 -std=c++11 -w $INC -c nf_gpu_common.cpp
g++ -O2 -std=c++11 -w $INC -c nf_gpu_opencl.cpp
g++ -O2 -std=c++11 -w $INC -c nf_gpu_cuda.cpp
# CPU: fully static
g++ -O3 -static -Wl,-u,pthread_once -Wl,-u,pthread_getspecific -Wl,-u,pthread_setspecific -Wl,-u,pthread_create -Wl,-u,pthread_join -Wl,-u,pthread_equal -Wl,-u,pthread_self -Wl,-u,pthread_detach -Wl,-u,pthread_cancel -Wl,-u,pthread_mutex_lock -Wl,-u,pthread_mutex_trylock -Wl,-u,pthread_mutex_unlock -Wl,-u,pthread_mutex_init -Wl,-u,pthread_mutex_destroy -Wl,-u,pthread_cond_init -Wl,-u,pthread_cond_broadcast -Wl,-u,pthread_cond_signal -Wl,-u,pthread_cond_wait -Wl,-u,pthread_cond_destroy -Wl,-u,pthread_mutexattr_init -Wl,-u,pthread_mutexattr_settype -Wl,-u,pthread_mutexattr_destroy -Wl,-u,pthread_key_create -Wl,-u,pthread_key_delete -o GetDecics_cpu GetDecics.o TgtMartinet.o nf_fdtest.o polDiscTest_cpu.o nf_gpu_stub.o pdfilter_v3.o pdfilter_base.o \
  $BL/libboinc_api.a $BL/libboinc.a -L$P/Olinux-x86_64 -l:libpari.a -l:libgfortran.a -l:libquadmath.a -l:libgmp.a -lm -lpthread
# GPU: OpenCL is loaded from the system, everything else static
g++ -O3 -o GetDecics_gpu GetDecics.o TgtMartinet.o nf_fdtest.o polDiscTest_cpu.o nf_gpu_common.o nf_gpu_opencl.o pdfilter_v3.o pdfilter_base.o \
  $BL/libboinc_opencl.a $BL/libboinc_api.a $BL/libboinc.a -L$P/Olinux-x86_64 -l:libpari.a \
  -static-libgcc -static-libstdc++ -l:libgfortran.a -l:libquadmath.a -l:libgmp.a -lOpenCL -lm -lpthread
# GPU (CUDA): the driver library is loaded at run time, nothing CUDA is linked
g++ -O3 -o GetDecics_cuda GetDecics.o TgtMartinet.o nf_fdtest.o polDiscTest_cpu.o nf_gpu_common.o nf_gpu_cuda.o pdfilter_v3.o pdfilter_base.o   $BL/libboinc_api.a $BL/libboinc.a -L$P/Olinux-x86_64 -l:libpari.a   -static-libgcc -static-libstdc++ -l:libgfortran.a -l:libquadmath.a -l:libgmp.a -ldl -lm -lpthread
cp GetDecics_cpu GetDecics_cpu.unstripped
strip GetDecics_cpu GetDecics_gpu GetDecics_cuda
ls -la GetDecics_cpu GetDecics_gpu GetDecics_cuda
# The GPU programs use the system's C library and need the newest glibc version among the functions they use.  Built on
# Ubuntu 20.04 (glibc 2.31) that is 2.29, for exp, log and pow (Ubuntu 20.04, Debian 11 and later); v0.6.1 and older, built
# on Ubuntu 22.04, needed glibc 2.34 and stopped at start elsewhere ("version `GLIBC_2.34' not found").  A build on a newer
# system fails here unless MAX_GLIBC is raised (e.g. MAX_GLIBC=2.34 in an Ubuntu 22.04 chroot).
MAX_GLIBC=${MAX_GLIBC:-2.29}
for b in GetDecics_gpu GetDecics_cuda; do
  g=$(objdump -T $b | grep -o 'GLIBC_[0-9][0-9.]*' | sed 's/GLIBC_//' | sort -uV | tail -1)
  echo "$b needs glibc $g"
  if [ "$(printf '%s\n%s\n' "$g" "$MAX_GLIBC" | sort -V | tail -1)" != "$MAX_GLIBC" ]; then
    echo "$b needs glibc $g, newer than $MAX_GLIBC: build it on an older system"; exit 1
  fi
done
# The GPU programs may load only what every Linux system that can run them has: the C library and, for OpenCL, the loader
# that comes with the graphics driver.  Any other shared library (up to v0.6.0 libquadmath.so.0, which only systems with
# gfortran or its runtime have) stops every task with exit code 127 before it starts, wherever that library is missing.
for b in GetDecics_gpu GetDecics_cuda; do
  libs=$(readelf -d $b | sed -n 's/.*Shared library: \[\(.*\)\]/\1/p' | tr '\n' ' ')
  echo "$b loads: $libs"
  extra=$(echo $libs | tr ' ' '\n' | grep -v -x -E 'libc\.so\.6|libm\.so\.6|libpthread\.so\.0|libdl\.so\.2|ld-linux-x86-64\.so\.2|libOpenCL\.so\.1' || true)
  if [ -n "$extra" ]; then echo "$b needs libraries a volunteer may not have: $extra"; exit 1; fi
done
echo PK_LINUX_OK
