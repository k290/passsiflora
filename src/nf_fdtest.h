// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 Alperen Yavuz
// nf_fdtest.h -- an exact pre-test in front of PARI's discf, the field-discriminant test of GetDecics
// (docs/fielddisc_pretest.tex; the section numbers below are that document's).
//
// A polynomial f that passes the polynomial-discriminant test and is irreducible is a result exactly when its field
// discriminant d_K has no prime factor outside S.  disc f = ind(f)^2 d_K (the index formula), so a prime p outside S that
// divides disc f but not the index ind(f) divides d_K, and f fails (the rejection rule, Section 3).  Dedekind's criterion
// (Section 4) proves p !| ind(f) with arithmetic modulo p.  The pre-test (Section 6) tries it at the small primes dividing
// disc f and at the prime q when what remains of disc f is a power of q; when it proves a failure, discf is not called.  It
// never rejects a polynomial that passes (the exactness theorem), so the counters and the output file are those of
// upstream's code (the corollary "the output is unchanged": the pre-test runs after isirreducible and irrCount++).
//
// Included by TgtMartinet.cpp after pari.h.  Environment, read once:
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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include <inttypes.h>
#include <vector>

// No word-size macro of PARI (signe, lg, lgefint, varn, degpol, ...) is used here, only library functions and the inline
// functions of pari.h.  PARI on 64-bit Windows defines "long" as "long long" (parigen.h), and TgtMartinet.h undefines it
// again after including pari.h, so in this file a long has 32 bits on Windows: PARI's macros, expanded here, would read
// its 64-bit words with a 32-bit long (signe() of a large integer came out 0, and the pre-test rejected nothing there).
// The inline functions were compiled inside pari.h, with PARI's definition.

// B = 10^5 (whitepaper, "The bound B and the cap Q"): B changes only the speed, never the result.  On the 122,092
// polynomials that reach the stage in the 31 test work units the stage takes 33.3 s at B = 10^5 against 143.6 s without the
// pre-test, 6.1% above the floor that no B, measured or not, can beat; B = 3*10^4 and 3*10^5 cost 5 and 8% more.
#define NF_FD_BOUND 100000

// Q: step 3 tries q only when q < 2^NF_FD_QBITS, so that its primality proof is cheap (BPSW); on the 31 units removing
// the cap rejects no further polynomial (same section).
#define NF_FD_QBITS 64

static bool nfFdReady = false, nfFdOff = false, nfFdVerify = false, nfFdStats = false;
static int64_t nfFdBound = NF_FD_BOUND;
static int nfFdQBits = NF_FD_QBITS;
static std::vector<ulong> nfFdPrimes;            // the primes below nfFdBound
static int64_t nfFdCalls = 0, nfFdRejected = 0;
static int64_t nfFdTries = 0, nfFdDedCalls = 0, nfFdStep3 = 0;   // trial divisions, Dedekind tests, step-3 attempts (cost model)
static int64_t nfFdQBig = 0, nfFdQMaxBits = 0;                    // step 3: cofactor bases q >= 2^64, and the largest q's bits
static double nfFdTimePre = 0, nfFdTimeDiscf = 0, nfFdTimeStep3 = 0;   // nfFdTimeStep3: step 3 alone (cost model)
static char nfFdLastPrime[64];                   // the prime of the last rejection (NF_FDVERIFY's message)
static FILE *nfFdDump = NULL;                    // NF_FDDUMP: every polynomial that reaches the stage, for measurements

static double nfFdNow()
{
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void nfFdReadEnv()
{
  const char *v = getenv("NF_NOFDTEST");  nfFdOff = (v && *v=='1');
  v = getenv("NF_FDVERIFY");  nfFdVerify = (v && *v=='1');
  v = getenv("NF_VERIFY");    if(v && *v=='1') nfFdVerify = true;
  v = getenv("NF_FDBOUND");   if(v && atoll(v) >= 2 && atoll(v) <= 100000000LL) nfFdBound = atoll(v);
  v = getenv("NF_FDSTATS");   nfFdStats = (v && *v=='1') || nfFdVerify;
}

// The primes below B, by a sieve of Eratosthenes in int64_t (a long has 32 bits on Windows and 32-bit ARM, and p*p would
// overflow there for p > 46340).  B <= 10^8: the sieve takes at most 10^8 bytes, and p*p <= 10^16 < 2^63.
static void nfFdInitPrimes(int64_t B)
{
  nfFdBound = B;
  nfFdPrimes.clear();
  std::vector<char> comp((size_t)B, 0);
  for(int64_t p = 2; p < B; p++) {
    if(comp[(size_t)p]) continue;
    nfFdPrimes.push_back((ulong)p);
    for(int64_t m = p*p; m < B; m += p) comp[(size_t)m] = 1;
    }
}

// The counts and times (NF_FDSTATS=1 or NF_FDVERIFY=1); called when the search has finished, also when no polynomial
// reached the stage (calls=0), so that a test can require the counts of every work unit.
static void nfFdReport()
{
  if(!nfFdReady) nfFdReadEnv();
  if(!nfFdStats) return;
  fprintf(stderr, "NF_FDTEST calls=%" PRId64 " rejected=%" PRId64 " pretest=%.3f s discf=%.3f s bound=%" PRId64 "%s\n",
          nfFdCalls, nfFdRejected, nfFdTimePre, nfFdTimeDiscf, nfFdBound, nfFdOff ? " (off)" : "");
}

static void nfFdSetup()
{
  if(nfFdReady) return;
  nfFdReady = true;
  nfFdReadEnv();
  if(nfFdOff)
    fprintf(stderr, "Field-discriminant pre-test: off (NF_NOFDTEST=1).\n");
  else
    fprintf(stderr, "Field-discriminant pre-test: Dedekind's criterion at the primes below %" PRId64 "%s.\n", nfFdBound,
            nfFdVerify ? "; every rejection checked with discf (NF_FDVERIFY)" : "");
  nfFdInitPrimes(nfFdBound);
  const char *d = getenv("NF_FDDUMP");
  if(d && *d)  nfFdDump = fopen(d, "a");
}

// NF_FDDUMP: one line per polynomial that reaches the stage, "S;f" in PARI's syntax (pdfilter_Test/test_fdtest.cpp reads it).
static void nfFdWriteDump(GEN f, GEN Sg)
{
  char *ss = GENtostr(Sg), *fs = GENtostr(f);
  fprintf(nfFdDump, "%s;%s\n", ss, fs);
  fflush(nfFdDump);
  free(ss);  free(fs);
}

// Dedekind's criterion at the prime p (Section 4, and dedekind_ok in Appendix A): factor f mod p as the product of the
// phi_i^e_i, lift the phi_i to monic integer polynomials (FpX_factor gives them with coefficients in [0, p)), put
// G = prod phi_i and H = prod phi_i^(e_i - 1) over Z and F = (GH - f)/p.  Returns 1 when gcd(F, G, H) = 1 mod p: then p
// does not divide the index of f (Dedekind's criterion).
static int nfDedekindOk(GEN f, GEN p)
{
  pari_sp av = avma;
  GEN fa = FpX_factor(f, p), P = gel(fa,1), E = gel(fa,2);
  long n = glength(P), v = gvar(f);                   // E is a t_VECSMALL: E[i] is the exponent of P[i]
  GEN G = pol_1(v), H = pol_1(v);
  for(long i = 1; i <= n; i++) {
    GEN phi = gel(P,i);
    G = ZX_mul(G, phi);
    for(long k = 1; k < E[i]; k++)  H = ZX_mul(H, phi);
    }
  GEN T = ZX_sub(ZX_mul(G, H), f);
  if(!gequal0(FpX_red(T, p))) {      // G*H == f (mod p) holds by construction: this would be a fault of this code
    char *fs = GENtostr(f), *ps = GENtostr(p);
    fprintf(stderr, "NF_FDTEST internal error: G*H != f mod %s for f = %s.  Aborting.\n", ps, fs);
    exit(7);
    }
  GEN F = ZX_Z_divexact(T, p);
  GEN g = FpX_gcd(FpX_gcd(FpX_red(F, p), FpX_red(G, p), p), FpX_red(H, p), p);
  int ok = (poldegree(g, -1) == 0);
  avma = av;
  return ok;
}

static void nfFdNote(GEN p)
{
  char *s = GENtostr(p);
  strncpy(nfFdLastPrime, s, sizeof(nfFdLastPrime)-1);
  nfFdLastPrime[sizeof(nfFdLastPrime)-1] = 0;
  free(s);
}

// The pre-test (Section 6).  f is monic and irreducible, Sg holds the primes of S.  Returns 1 when f provably fails the
// field-discriminant test (the exactness theorem), 0 when it is undecided.
static int nfFdPretest(GEN f, GEN Sg, int numPrimes)
{
  pari_sp av = avma;
  // Step 1: N = |disc f| with every prime of S divided out.
  GEN N = absi(ZX_disc(f));
  if(gequal0(N)) { avma = av; return 0; }    // cannot happen for an irreducible f
  ulong s[8];
  int ns = 0;
  for(int k = 1; k <= numPrimes && ns < 8; k++) {
    s[ns] = itou(gel(Sg,k));
    if(umodiu(N, s[ns]) == 0)  Z_lvalrem(N, s[ns], &N);
    ns++;
    }
  // Step 2: the primes p < B outside S, in increasing order.
  for(size_t i = 0; i < nfFdPrimes.size(); i++) {
    ulong p = nfFdPrimes[i];
    bool inS = false;
    for(int k = 0; k < ns; k++)  if(s[k] == p) inS = true;
    if(inS) continue;
    nfFdTries++;
    if(umodiu(N, p) != 0) continue;
    GEN P = utoipos(p);
    nfFdDedCalls++;
    if(nfDedekindOk(f, P)) { nfFdNote(P);  avma = av;  return 1; }
    Z_lvalrem(N, p, &N);
    }
  // Step 3: what is left a power of a prime q (q is proved prime; below 2^nfFdQBits the proof is cheap, larger q are left).
  if(!is_pm1(N)) {
    double t3 = nfFdNow();
    GEN q = N;
    if(!Z_isanypower(N, &q))  q = N;
    nfFdStep3++;
    if(expi(q) >= 64)  nfFdQBig++;
    if(expi(q) + 1 > nfFdQMaxBits)  nfFdQMaxBits = expi(q) + 1;
    int r = expi(q) < nfFdQBits && isprime(q) && (nfFdDedCalls++, nfDedekindOk(f, q));
    nfFdTimeStep3 += nfFdNow() - t3;
    if(r) { nfFdNote(q);  avma = av;  return 1; }
    }
  avma = av;                                  // Step 4: undecided
  return 0;
}

// Upstream's field-discriminant test, unchanged (TgtMartinet.cpp): 1 if f passes.
static int nfFdStock(GEN f_L, GEN Sg, int numPrimes)
{
  GEN fldDisc = discf(f_L);
  for(int k=1;k<=numPrimes;++k)
    fldDisc = gdiv(fldDisc,gpowgs((GEN)Sg[k],ggval(fldDisc,(GEN)Sg[k])));
  return gcmp1(gabs(fldDisc,DEFAULTPREC));
}

// The field-discriminant test with the pre-test in front: 1 if f passes (fdCount++ and output, as upstream).
static int nfFieldDiscPasses(GEN f_L, GEN Sg, int numPrimes)
{
  nfFdSetup();
  nfFdCalls++;
  if(nfFdDump)  nfFdWriteDump(f_L, Sg);
  pari_sp av = avma;
  if(!nfFdOff) {
    double t0 = nfFdNow();
    int rejected = nfFdPretest(f_L, Sg, numPrimes);
    nfFdTimePre += nfFdNow() - t0;
    if(rejected) {
      nfFdRejected++;
      if(nfFdVerify && nfFdStock(f_L, Sg, numPrimes)) {
        char *fs = GENtostr(f_L);
        fprintf(stderr, "NF_FDVERIFY: the pre-test rejected %s at p = %s, but it passes the field-discriminant test.  "
                        "Aborting.\n", fs, nfFdLastPrime);
        exit(7);
        }
      avma = av;
      return 0;
      }
    }
  double t1 = nfFdNow();
  int pass = nfFdStock(f_L, Sg, numPrimes);
  nfFdTimeDiscf += nfFdNow() - t1;
  avma = av;
  return pass;
}

#endif
