// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 Alperen Yavuz
// test_fdtest.cpp -- the field-discriminant pre-test of src/nf_fdtest.h (included, not copied) on the polynomials that reach
// the stage in real work units, as the application dumps them with NF_FDDUMP (lines "S;f").  docs/whitepaper.tex, Section
// "The field-discriminant pre-test".  Built by build-linux.sh (TEST=test_fdtest.cpp, PARI= the PARI tree the application
// links); fdtest_checks.sh makes the dumps and runs everything.
//
//   test_fdtest verify B1,B2,... file...   upstream's verdict (discf, the stage's own code) for every polynomial, then the
//                                          pre-test at every B and at Q = 2^32 and 2^64.  Exit status 1 on any rejection of a
//                                          polynomial that passes, on a violation of the nesting lemma (rejected at B1 but not
//                                          at B2 >= B1, or at Q = 2^32 but not at 2^64), or when a second run at the default
//                                          bound differs from the first, polynomial by polynomial and prime by prime.
//   test_fdtest time B1,B2,... file...     per B: rejections, trial divisions, Dedekind tests, step-3 attempts, the time of the
//                                          pre-test and the time of discf on the polynomials it leaves (each polynomial's own
//                                          discf time, measured once); the stage's time with the pre-test's cost scaled by
//                                          1/2 and by 2; then step 3 at the default bound with Q = 2^32, 2^64 and no cap.
//   test_fdtest first L file...            the first prime below L at which step 2 alone rejects, for every polynomial that
//                                          fails, by decade.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <string>
#include <vector>
#include <algorithm>
#include "pari.h"
#include "../src/nf_fdtest.h"

struct Poly { std::string s, f; };
static std::vector<Poly> polys;

static void load(int argc, char **argv, int first)
{
  static char line[1 << 16];
  for(int a = first; a < argc; a++) {
    FILE *fp = fopen(argv[a], "r");
    if(!fp) { perror(argv[a]); exit(2); }
    while(fgets(line, sizeof line, fp)) {
      char *nl = strchr(line, '\n');  if(nl) *nl = 0;
      char *sc = strchr(line, ';');   if(!sc) continue;
      *sc = 0;
      polys.push_back(Poly{line, sc + 1});
      }
    fclose(fp);
    }
  if(polys.empty()) { fprintf(stderr, "no polynomials in the dump files\n"); exit(2); }
}

static std::vector<long long> parseList(const char *s)
{
  std::vector<long long> v;
  for(const char *p = s; *p; ) {
    v.push_back(atoll(p));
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
static double pass(std::vector<char> &rej, std::vector<std::string> *primes, std::vector<double> *tpre)
{
  size_t n = polys.size();
  rej.assign(n, 0);
  if(primes) primes->assign(n, std::string());
  if(tpre) tpre->assign(n, 0);
  double total = 0;
  for(size_t i = 0; i < n; i++) {
    pari_sp av = avma;
    GEN f, S;  int np;
    parse(i, &f, &S, &np);
    double t0 = nfFdNow();
    int r = nfFdPretest(f, S, np);
    double dt = nfFdNow() - t0;
    total += dt;
    if(tpre) (*tpre)[i] = dt;
    rej[i] = (char)r;
    if(r && primes) (*primes)[i] = nfFdLastPrime;
    avma = av;
    }
  return total;
}

static int verify(const std::vector<long long> &Bs)
{
  size_t n = polys.size();
  std::vector<char> truth;  std::vector<double> tdisc;
  truths(truth, tdisc);
  size_t passes = 0;
  for(size_t i = 0; i < n; i++) passes += truth[i];
  printf("verify: %zu polynomials, %zu pass the field-discriminant test, %zu fail\n", n, passes, n - passes);
  long long bad = 0;
  const int Qs[2] = {32, 64};
  std::vector<std::vector<std::vector<char> > > rej(2, std::vector<std::vector<char> >(Bs.size()));
  printf("%10s %4s %10s %10s %9s\n", "B", "Q", "rejected", "undecided", "share");
  for(int qi = 0; qi < 2; qi++) {
    nfFdQBits = Qs[qi];
    for(size_t bi = 0; bi < Bs.size(); bi++) {
      nfFdInitPrimes(Bs[bi]);
      pass(rej[qi][bi], NULL, NULL);
      size_t r = 0;
      for(size_t i = 0; i < n; i++) {
        r += rej[qi][bi][i];
        if(rej[qi][bi][i] && truth[i]) {
          printf("WRONG REJECTION at B=%lld Q=2^%d: %s;%s\n", Bs[bi], Qs[qi], polys[i].s.c_str(), polys[i].f.c_str());
          bad++;
          }
        }
      printf("%10lld 2^%2d %10zu %10zu %8.2f%%\n", Bs[bi], Qs[qi], r, n - r, 100.0 * r / (n - passes ? n - passes : 1));
      }
    }
  for(int qi = 0; qi < 2; qi++)
    for(size_t bi = 1; bi < Bs.size(); bi++)
      for(size_t i = 0; i < n; i++)
        if(rej[qi][bi-1][i] && !rej[qi][bi][i]) {
          printf("NESTING (B) violated: B=%lld rejects, B=%lld does not: %s\n", Bs[bi-1], Bs[bi], polys[i].f.c_str());  bad++;
          }
  for(size_t bi = 0; bi < Bs.size(); bi++)
    for(size_t i = 0; i < n; i++)
      if(rej[0][bi][i] && !rej[1][bi][i]) {
        printf("NESTING (Q) violated at B=%lld: Q=2^32 rejects, Q=2^64 does not: %s\n", Bs[bi], polys[i].f.c_str());  bad++;
        }
  // repeatability: two runs at the default bound give the same rejections at the same primes
  nfFdQBits = NF_FD_QBITS;
  nfFdInitPrimes(NF_FD_BOUND);
  std::vector<char> r1, r2;  std::vector<std::string> p1, p2;
  pass(r1, &p1, NULL);
  pass(r2, &p2, NULL);
  long long diff = 0;
  for(size_t i = 0; i < n; i++)  if(r1[i] != r2[i] || p1[i] != p2[i]) diff++;
  printf("repeat at B=%d, Q=2^%d: %lld polynomials differ\n", NF_FD_BOUND, NF_FD_QBITS, diff);
  bad += diff;
  printf("VERIFY %s: %lld violations\n", bad ? "FAILED" : "OK", bad);
  return bad ? 1 : 0;
}

static int timing(const std::vector<long long> &Bs)
{
  size_t n = polys.size();
  std::vector<char> truth;  std::vector<double> tdisc;
  truths(truth, tdisc);
  double tall = 0;
  for(size_t i = 0; i < n; i++) tall += tdisc[i];
  printf("time: %zu polynomials, discf on all of them %.3f s (%.3f ms each)\n", n, tall, 1e3 * tall / n);
  printf("%10s %9s %9s %12s %9s %8s %9s %9s %9s %9s %9s\n", "B", "rejected", "left", "trial div", "Dedekind", "step 3",
         "pre-test", "discf", "stage", "r=1/2", "r=2");
  std::vector<char> rej;
  for(size_t bi = 0; bi < Bs.size(); bi++) {
    nfFdQBits = NF_FD_QBITS;
    nfFdInitPrimes(Bs[bi]);
    nfFdTries = nfFdDedCalls = nfFdStep3 = 0;
    double tpre = pass(rej, NULL, NULL), tleft = 0;
    size_t r = 0;
    for(size_t i = 0; i < n; i++) { if(rej[i]) r++; else tleft += tdisc[i]; }
    printf("%10lld %9zu %9zu %12lld %9lld %8lld %8.3fs %8.3fs %8.3fs %8.3fs %8.3fs\n", Bs[bi], r, n - r,
           (long long)nfFdTries, (long long)nfFdDedCalls, (long long)nfFdStep3, tpre, tleft, tpre + tleft,
           0.5 * tpre + tleft, 2 * tpre + tleft);
    }
  printf("step 3 at B=%d:\n", NF_FD_BOUND);
  const int Qs[3] = {32, 64, 100000};
  for(int qi = 0; qi < 3; qi++) {
    nfFdQBits = Qs[qi];
    nfFdInitPrimes(NF_FD_BOUND);
    nfFdStep3 = nfFdQBig = nfFdQMaxBits = 0;
    double tpre = pass(rej, NULL, NULL), tleft = 0;
    size_t r = 0;
    for(size_t i = 0; i < n; i++) { if(rej[i]) r++; else tleft += tdisc[i]; }
    printf("  Q=%s: rejected %zu, step-3 attempts %lld, of them q >= 2^64: %lld, largest q: %lld bits, pre-test %.3f s, "
           "stage %.3f s\n", qi == 2 ? "none" : (qi ? "2^64" : "2^32"), r, (long long)nfFdStep3, (long long)nfFdQBig,
           (long long)nfFdQMaxBits, tpre, tpre + tleft);
    }
  return 0;
}

static int first(long long L)
{
  size_t n = polys.size();
  std::vector<char> truth;  std::vector<double> tdisc;
  truths(truth, tdisc);
  nfFdQBits = 0;                   // step 2 alone
  nfFdInitPrimes(L);
  std::vector<char> rej;  std::vector<std::string> primes;
  pass(rej, &primes, NULL);
  long long dec[12] = {0}, none = 0, fails = 0, bad = 0;
  for(size_t i = 0; i < n; i++) {
    if(truth[i]) { if(rej[i]) bad++; continue; }
    fails++;
    if(!rej[i]) { none++; continue; }
    long long p = atoll(primes[i].c_str());
    int d = 0;
    while(p >= 10 && d < 11) { p /= 10; d++; }
    dec[d]++;
    }
  printf("first: %lld polynomials fail; the first prime below %lld at which step 2 rejects them:\n", fails, L);
  long long cum = 0;
  for(int d = 0; d < 12; d++) {
    if(!dec[d]) continue;
    cum += dec[d];
    printf("  [10^%d, 10^%d): %9lld  (%6.2f%%, up to here %6.2f%%)\n", d, d + 1, dec[d], 100.0 * dec[d] / fails,
           100.0 * cum / fails);
    }
  printf("  none below %lld: %lld (%6.2f%%)\n", L, none, 100.0 * none / (fails ? fails : 1));
  if(bad) printf("WRONG REJECTIONS: %lld\n", bad);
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
  else if(!strcmp(argv[1], "first")) rc = first(atoll(argv[2]));
  else { fprintf(stderr, "unknown mode %s\n", argv[1]); rc = 2; }
  pari_close();
  return rc;
}
