// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 Alperen Yavuz
// test_fdtest.cpp -- the field-discriminant pre-test of src/nf_fdtest.cpp (linked, not copied, through its interface
// src/nf_fdtest.h) on the polynomials that reach the stage in real work units, as the application dumps them with NF_FDDUMP
// (lines "S;f").  docs/whitepaper.tex, Section "The field-discriminant pre-test".  Built by build-linux.sh or
// build-windows.sh (TEST=test_fdtest.cpp, PARI= the PARI tree the application links), which compile src/nf_fdtest.cpp on its
// own, as the application does; fdtest_checks.sh makes the dumps and runs everything.
//
//   test_fdtest verify B1,B2,... file...   upstream's verdict (discf, the stage's own code) for every polynomial, then the
//                                          pre-test at every B and at Q = 2^32 and 2^64.  Exit status 1 on any rejection of a
//                                          polynomial that passes, on a violation of the nesting lemma (rejected at B1 but not
//                                          at B2 >= B1, or at Q = 2^32 but not at 2^64), or when a second run at the default
//                                          bound differs from the first, polynomial by polynomial and prime by prime.
//   test_fdtest time B1,B2,... file...     per B: rejections, trial divisions, Dedekind tests, step-3 attempts, the time of the
//                                          pre-test and of its steps 1 and 2, the time of discf on the polynomials it leaves
//                                          (each polynomial's own discf time), the stage's time, also with the pre-test's cost
//                                          scaled by 1/2 and by 2; the floor that no B, measured or not, can beat (below,
//                                          timing()); then step 3 at the default bound with Q = 2^32, 2^64 and no cap.
//                                          Every time is the fastest of several measurements (NF_FDREPEAT, default 3).
//   test_fdtest first L file...            the first prime below L at which step 2 alone rejects, for every polynomial that
//                                          fails, by decade.
// No "long long" is spelled here: on 64-bit Windows pari.h defines long as long long.  Counts are int64_t, printed with PRId64.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <string>
#include <vector>
#include <algorithm>
#include "pari.h"
#include "../src/nf_fdtest.h"

struct Poly { std::string s, f; };
static std::vector<Poly> polys;
typedef int64_t I;

static void load(int argc, char **argv, int first)
{
  static char line[1 << 16];
  for(int a = first; a < argc; a++) {
    FILE *fp = fopen(argv[a], "r");
    if(!fp) { perror(argv[a]); exit(2); }
    while(fgets(line, sizeof line, fp)) {
      char *e = line + strlen(line);
      while(e > line && (e[-1] == '\n' || e[-1] == '\r')) *--e = 0;
      char *sc = strchr(line, ';');
      if(!sc) continue;
      *sc = 0;
      polys.push_back(Poly{line, sc + 1});
      }
    fclose(fp);
    }
  if(polys.empty()) { fprintf(stderr, "no polynomials in the dump files\n"); exit(2); }
}

static std::vector<I> parseList(const char *s)
{
  std::vector<I> v;
  for(const char *p = s; *p; ) {
    v.push_back((I)atof(p));
    const char *c = strchr(p, ',');
    if(!c) break;
    p = c + 1;
    }
  std::sort(v.begin(), v.end());
  return v;
}

// f and S of polynomial i, on the PARI stack
static void parse(size_t i, GEN *f, GEN *S, int *np)
{
  *S = gp_read_str(polys[i].s.c_str());
  *f = gp_read_str(polys[i].f.c_str());
  *np = (int)glength(*S);
}

// upstream's verdict for every polynomial (1 = passes), and each one's discf time
static void truths(std::vector<char> &truth, std::vector<double> &tdisc)
{
  size_t n = polys.size();
  truth.assign(n, 0);  tdisc.assign(n, 0);
  for(size_t i = 0; i < n; i++) {
    pari_sp av = avma;
    GEN f, S;  int np;
    parse(i, &f, &S, &np);
    double t0 = nfFdNow();
    truth[i] = (char)nfFdStock(f, S, np);
    tdisc[i] = nfFdNow() - t0;
    avma = av;
    }
}

// one pass of the pre-test over all polynomials; rej[i] = 1 if rejected; primes[i] = the prime of the rejection
static double pass(std::vector<char> &rej, std::vector<std::string> *primes)
{
  size_t n = polys.size();
  rej.assign(n, 0);
  if(primes) primes->assign(n, std::string());
  double total = 0;
  for(size_t i = 0; i < n; i++) {
    pari_sp av = avma;
    GEN f, S;  int np;
    parse(i, &f, &S, &np);
    double t0 = nfFdNow();
    int r = nfFdPretest(f, S, np);
    total += nfFdNow() - t0;
    rej[i] = (char)r;
    if(r && primes) (*primes)[i] = nfFdLastPrime;
    avma = av;
    }
  return total;
}

static int verify(const std::vector<I> &Bs)
{
  I n = (I)polys.size();
  std::vector<char> truth;  std::vector<double> tdisc;
  truths(truth, tdisc);
  I passes = 0;
  for(I i = 0; i < n; i++) passes += truth[i];
  printf("verify: %" PRId64 " polynomials, %" PRId64 " pass the field-discriminant test, %" PRId64 " fail\n", n, passes, n - passes);
  I bad = 0;
  const int Qs[2] = {32, 64};
  std::vector<std::vector<std::vector<char> > > rej(2, std::vector<std::vector<char> >(Bs.size()));
  printf("%10s %5s %10s %10s %9s\n", "B", "Q", "rejected", "undecided", "share");
  for(int qi = 0; qi < 2; qi++) {
    nfFdQBits = Qs[qi];
    for(size_t bi = 0; bi < Bs.size(); bi++) {
      nfFdInitPrimes(Bs[bi]);
      pass(rej[qi][bi], NULL);
      I r = 0;
      for(I i = 0; i < n; i++) {
        r += rej[qi][bi][i];
        if(rej[qi][bi][i] && truth[i]) {
          printf("WRONG REJECTION at B=%" PRId64 " Q=2^%d: %s;%s\n", Bs[bi], Qs[qi], polys[i].s.c_str(), polys[i].f.c_str());
          bad++;
          }
        }
      printf("%10" PRId64 " 2^%-3d %10" PRId64 " %10" PRId64 " %8.2f%%\n", Bs[bi], Qs[qi], r, n - r,
             100.0 * r / (n - passes ? n - passes : 1));
      }
    }
  for(int qi = 0; qi < 2; qi++)
    for(size_t bi = 1; bi < Bs.size(); bi++)
      for(I i = 0; i < n; i++)
        if(rej[qi][bi-1][i] && !rej[qi][bi][i]) {
          printf("NESTING (B) violated: B=%" PRId64 " rejects, B=%" PRId64 " does not: %s\n", Bs[bi-1], Bs[bi], polys[i].f.c_str());
          bad++;
          }
  for(size_t bi = 0; bi < Bs.size(); bi++)
    for(I i = 0; i < n; i++)
      if(rej[0][bi][i] && !rej[1][bi][i]) {
        printf("NESTING (Q) violated at B=%" PRId64 ": Q=2^32 rejects, Q=2^64 does not: %s\n", Bs[bi], polys[i].f.c_str());
        bad++;
        }
  // repeatability: two runs at the default bound give the same rejections at the same primes
  nfFdQBits = NF_FD_QBITS;
  nfFdInitPrimes(NF_FD_BOUND);
  std::vector<char> r1, r2;  std::vector<std::string> p1, p2;
  pass(r1, &p1);
  pass(r2, &p2);
  I diff = 0;
  for(I i = 0; i < n; i++)  if(r1[i] != r2[i] || p1[i] != p2[i]) diff++;
  printf("repeat at B=%d, Q=2^%d: %" PRId64 " polynomials differ\n", NF_FD_BOUND, NF_FD_QBITS, diff);
  bad += diff;
  printf("VERIFY %s: %" PRId64 " violations\n", bad ? "FAILED" : "OK", bad);
  return bad ? 1 : 0;
}

// The time mode.  A laptop's speed drifts (heat, other programs) by some percent between passes, so every time is the
// fastest of several measurements: each polynomial's discf twice, each pass of the pre-test NF_FDREPEAT times (default 3),
// the repetitions interleaved (the bounds in increasing, then decreasing order, ...).  Then the floor of the whitepaper's
// proposition "Every bound between two measured ones": with P12 the time of steps 1 and 2 and D the discf time of the
// polynomials left, every B in [B_i, B_i+1] has T(B) >= P12(B_i) + D(B_i+1), every B >= B_last has T(B) >= P12(B_last)
// + T0 (T0: discf on the polynomials that pass), and every B < B_first has T(B) >= D(B_first); the minimum of these over
// the grid is a floor for every B >= 2, measured or not.  The same with the pre-test's times scaled by r = 1/2 and 2.
static int timing(const std::vector<I> &Bs)
{
  I n = (I)polys.size();
  size_t k = Bs.size();
  const char *rv = getenv("NF_FDREPEAT");
  int R = rv && atoi(rv) > 0 ? atoi(rv) : 3;
  std::vector<char> truth, truth2;  std::vector<double> tdisc, t2;
  truths(truth, tdisc);
  truths(truth2, t2);
  double tall = 0, T0 = 0;
  I passes = 0;
  for(I i = 0; i < n; i++) {
    if(truth2[i] != truth[i]) { printf("discf gave two answers for %s\n", polys[i].f.c_str());  return 1; }
    if(t2[i] < tdisc[i]) tdisc[i] = t2[i];
    tall += tdisc[i];
    if(truth[i]) { T0 += tdisc[i];  passes++; }
    }
  printf("time: %" PRId64 " polynomials, discf on all of them %.3f s (%.3f ms each; fastest of 2), passes of the pre-test: "
         "fastest of %d\n", n, tall, 1e3 * tall / n, R);
  // No pre-test, whatever its B and Q, sends fewer polynomials to discf than the ones that pass.
  printf("discf on the %" PRId64 " that pass: T0 = %.3f s\n", passes, T0);
  std::vector<double> P(k, 1e300), P12(k, 1e300), D(k, 0);
  std::vector<I> rejected(k, -1), tries(k), ded(k), st3(k);
  std::vector<char> rej;
  for(int rep = 0; rep < R; rep++)
    for(size_t j = 0; j < k; j++) {
      size_t bi = rep % 2 ? k - 1 - j : j;
      nfFdQBits = NF_FD_QBITS;
      nfFdInitPrimes(Bs[bi]);
      nfFdTries = nfFdDedCalls = nfFdStep3 = 0;
      nfFdTimeStep3 = 0;
      double tpre = pass(rej, NULL), tleft = 0;
      I r = 0;
      for(I i = 0; i < n; i++) { if(rej[i]) r++; else tleft += tdisc[i]; }
      if(rejected[bi] >= 0 && rejected[bi] != r) { printf("two passes at B=%" PRId64 " differ\n", Bs[bi]);  return 1; }
      rejected[bi] = r;  tries[bi] = nfFdTries;  ded[bi] = nfFdDedCalls;  st3[bi] = nfFdStep3;  D[bi] = tleft;
      if(tpre < P[bi]) P[bi] = tpre;
      if(tpre - nfFdTimeStep3 < P12[bi]) P12[bi] = tpre - nfFdTimeStep3;
      }
  printf("%10s %9s %9s %12s %9s %8s %9s %9s %9s %9s %9s %9s\n", "B", "rejected", "left", "trial div", "Dedekind", "step 3",
         "pre-test", "steps1-2", "discf", "stage", "r=1/2", "r=2");
  for(size_t bi = 0; bi < k; bi++)
    printf("%10" PRId64 " %9" PRId64 " %9" PRId64 " %12" PRId64 " %9" PRId64 " %8" PRId64
           " %8.3fs %8.3fs %8.3fs %8.3fs %8.3fs %8.3fs\n",
           Bs[bi], rejected[bi], n - rejected[bi], tries[bi], ded[bi], st3[bi], P[bi], P12[bi], D[bi], P[bi] + D[bi],
           0.5 * P[bi] + D[bi], 2 * P[bi] + D[bi]);
  const double rs[3] = {1, 0.5, 2};
  for(int ri = 0; ri < 3; ri++) {
    double r = rs[ri];
    double fl = D[0];  std::string where = "B < " + std::to_string(Bs[0]);
    for(size_t bi = 0; bi + 1 < k; bi++)
      if(r * P12[bi] + D[bi+1] < fl) {
        fl = r * P12[bi] + D[bi+1];
        where = "[" + std::to_string(Bs[bi]) + ", " + std::to_string(Bs[bi+1]) + "]";
        }
    if(r * P12[k-1] + T0 < fl) { fl = r * P12[k-1] + T0;  where = "B >= " + std::to_string(Bs[k-1]); }
    size_t best = 0, def = k;
    for(size_t bi = 0; bi < k; bi++) {
      if(r * P[bi] + D[bi] < r * P[best] + D[best]) best = bi;
      if(Bs[bi] == NF_FD_BOUND) def = bi;
      }
    printf("r=%-3s floor for every B: %.3f s (in %s); best measured B=%" PRId64 ": %.3f s (+%.1f%%)", ri == 1 ? "1/2" : (ri ? "2" : "1"),
           fl, where.c_str(), Bs[best], r * P[best] + D[best], 100 * ((r * P[best] + D[best]) / fl - 1));
    if(def < k) printf("; B=%d: %.3f s (+%.1f%%)", NF_FD_BOUND, r * P[def] + D[def], 100 * ((r * P[def] + D[def]) / fl - 1));
    printf("\n");
    }
  printf("step 3 at B=%d:\n", NF_FD_BOUND);
  const int Qs[3] = {32, 64, 100000};
  for(int qi = 0; qi < 3; qi++) {
    double tpre = 1e300, tleft = 0;
    I r = 0;
    for(int rep = 0; rep < R; rep++) {
      nfFdQBits = Qs[qi];
      nfFdInitPrimes(NF_FD_BOUND);
      nfFdStep3 = nfFdQBig = nfFdQMaxBits = 0;
      double t = pass(rej, NULL);
      if(t < tpre) tpre = t;
      }
    for(I i = 0; i < n; i++) { if(rej[i]) r++; else tleft += tdisc[i]; }
    printf("  Q=%s: rejected %" PRId64 ", step-3 attempts %" PRId64 ", of them q >= 2^64: %" PRId64 ", largest q: %" PRId64
           " bits, pre-test %.3f s, stage %.3f s\n", qi == 2 ? "none" : (qi ? "2^64" : "2^32"), r, (I)nfFdStep3, (I)nfFdQBig,
           (I)nfFdQMaxBits, tpre, tpre + tleft);
    }
  return 0;
}

static int first(I L)
{
  I n = (I)polys.size();
  std::vector<char> truth;  std::vector<double> tdisc;
  truths(truth, tdisc);
  nfFdQBits = 0;                   // step 2 alone
  nfFdInitPrimes(L);
  std::vector<char> rej;  std::vector<std::string> primes;
  pass(rej, &primes);
  I dec[12] = {0}, none = 0, fails = 0, bad = 0;
  for(I i = 0; i < n; i++) {
    if(truth[i]) { if(rej[i]) bad++; continue; }
    fails++;
    if(!rej[i]) { none++; continue; }
    I p = (I)atof(primes[i].c_str());
    int d = 0;
    while(p >= 10 && d < 11) { p /= 10; d++; }
    dec[d]++;
    }
  printf("first: %" PRId64 " polynomials fail; the first prime below %" PRId64 " at which step 2 rejects them:\n", fails, L);
  I cum = 0;
  for(int d = 0; d < 12; d++) {
    if(!dec[d]) continue;
    cum += dec[d];
    printf("  [10^%d, 10^%d): %9" PRId64 "  (%6.2f%%, up to here %6.2f%%)\n", d, d + 1, dec[d], 100.0 * dec[d] / fails,
           100.0 * cum / fails);
    }
  printf("  none below %" PRId64 ": %" PRId64 " (%6.2f%%)\n", L, none, 100.0 * none / (fails ? fails : 1));
  if(bad) printf("WRONG REJECTIONS: %" PRId64 "\n", bad);
  return bad ? 1 : 0;
}

int main(int argc, char **argv)
{
  if(argc < 4) {
    fprintf(stderr, "usage: %s verify|time B1,B2,... file...   or   %s first L file...\n", argv[0], argv[0]);
    return 2;
    }
  pari_init(300000000, 10000);      // as the application
  load(argc, argv, 3);
  int rc;
  if(!strcmp(argv[1], "verify"))     rc = verify(parseList(argv[2]));
  else if(!strcmp(argv[1], "time"))  rc = timing(parseList(argv[2]));
  else if(!strcmp(argv[1], "first")) rc = first((I)atof(argv[2]));
  else { fprintf(stderr, "unknown mode %s\n", argv[1]); rc = 2; }
  pari_close();
  return rc;
}
