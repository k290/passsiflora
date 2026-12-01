// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 Alperen Yavuz
// nf_fdtest.h -- the interface of the field-discriminant pre-test (nf_fdtest.cpp): an exact test in front of PARI's discf,
// the field-discriminant test of GetDecics (docs/whitepaper.tex, Section "The field-discriminant pre-test").
//
// Included by TgtMartinet.cpp after pari.h, and by pdfilter_Test/test_fdtest.cpp.  No declaration below uses long: on
// 64-bit Windows TgtMartinet.h undefines PARI's long again after pari.h, so a long has 32 bits in TgtMartinet.cpp and 64
// in nf_fdtest.cpp.  GEN, int, int64_t and double are the same in both.  The names are C++ names, which carry their
// parameter types, so a declaration that differed from the definition would fail to link rather than run.
//
// Environment, read once:
//   NF_NOFDTEST=1   no pre-test: every polynomial goes to discf, as in upstream's code
//   NF_FDVERIFY=1   (or NF_VERIFY=1) also run discf on every rejected polynomial; one that passes stops the task (exit 7)
//   NF_FDBOUND=n    the bound B of the trial primes (default NF_FD_BOUND), for measurements
//   NF_FDDUMP=file  append every polynomial that reaches the stage to file, for measurements (pdfilter_Test/test_fdtest.cpp)
//   NF_FDSTATS=1    when the search has finished, print  NF_FDTEST calls=.. rejected=.. pretest=..s discf=..s bound=..
//                   (also with NF_FDVERIFY=1).  TgtMartinet() calls nfFdReport, not atexit: on Windows boinc_finish ends
//                   the process without running atexit handlers.  The counts are those of this run of the program.
// Every task prints one status line, the first time a polynomial reaches the stage (as the filter does for its build):
//   Field-discriminant pre-test: Dedekind's criterion at the primes below 100000.
#ifndef NF_FDTEST_H
#define NF_FDTEST_H

#include <stdint.h>

// B = 10^5 (whitepaper, "The bound B and the cap Q"): B changes only the speed, never the result.  On the 122,092
// polynomials that reach the stage in the 31 test work units the stage takes 33.3 s at B = 10^5 against 143.6 s without the
// pre-test, 6.1% above the floor that no B, measured or not, can beat; B = 3*10^4 and 3*10^5 cost 5 and 8% more.
#define NF_FD_BOUND 100000

// Q: step 3 tries q only when q < 2^NF_FD_QBITS, so that its primality proof is cheap (BPSW); on the 31 units removing
// the cap rejects no further polynomial (same section).
#define NF_FD_QBITS 64

// The application's interface.  f_L is monic and irreducible, Sg the vector of the primes of S, numPrimes its length.
int  nfFieldDiscPasses(GEN f_L, GEN Sg, int numPrimes);   // 1 if f_L passes the field-discriminant test (upstream's verdict)
void nfFdReport();                                        // the NF_FDSTATS line, when the search has finished

// For measurements (pdfilter_Test/test_fdtest.cpp); the application does not use these.
int    nfFdPretest(GEN f, GEN Sg, int numPrimes);         // the pre-test alone: 1 = rejected (f fails), 0 = undecided
int    nfFdStock(GEN f_L, GEN Sg, int numPrimes);         // upstream's three lines alone: 1 if f_L passes
void   nfFdInitPrimes(int64_t B);                         // use the primes below B (2 <= B <= 10^8)
double nfFdNow();                                         // a monotonic clock, in seconds
extern int     nfFdQBits;                                 // Q
extern int64_t nfFdTries, nfFdDedCalls, nfFdStep3;        // trial divisions, Dedekind tests, step-3 attempts
extern int64_t nfFdQBig, nfFdQMaxBits;                    // step 3: bases q >= 2^64, and the largest q's bits
extern double  nfFdTimeStep3;                             // the time of step 3 alone
extern char    nfFdLastPrime[64];                         // the prime of the last rejection, in decimal

#endif
