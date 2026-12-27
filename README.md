# Erdős #470 ($10) — complete census of primitive weird numbers of the form 2^k·p·q·r·s·t up to 2^49

Finite partial result only. Erdős #470 asks (i) whether an odd weird
number exists ($10 prize) and (ii) whether there are infinitely many
primitive weird numbers. Both remain open; nothing here is
prize-eligible. All numbers below are even.

## Claim

A weird number is abundant (σ(n) > 2n) but not semiperfect (no subset
of its distinct proper divisors sums to n); it is primitive if no
proper divisor is weird. Let Δ(n) = σ(n) − 2n.

`data/terms_2pow49.txt` lists, with factorisations and Δ values, ALL
primitive weird numbers of the form

    n = 2^k · p · q · r · s · t,   k ≥ 1,  p < q < r < s < t odd primes,

with n ≤ 2^49 = 562,949,953,421,312. There are exactly 7:

    44257207676      = 2^2·11·37·59·523·881          Δ=8
    5832805095788    = 2^2·11·23·311·1493·12413      Δ=296
    71533833896404   = 2^2·11·23·313·1307·172787     Δ=88
    125258675788784  = 2^4·47·149·353·1307·2423      Δ=32
    147578947676144  = 2^4·43·211·367·1091·2539      Δ=32
    154978413004756  = 2^2·11·23·349·911·481667      Δ=88
    284033761640668  = 2^2·13·17·463·10891·63719     Δ=5704

These are primitive weird numbers with six distinct prime factors
and squarefree odd part (a subform of OEIS A258885). Three of them
(44,257,207,676; 125,258,675,788,784; 147,578,947,676,144) were
already known (see Prior work); the other four
(5,832,805,095,788; 71,533,833,896,404; 154,978,413,004,756;
284,033,761,640,668) were not located in OEIS (value searches
2026-12-27: no results) or in the literature checked below. We claim
completeness of the census up to 2^49, not novelty of every term.

## Prior work / novelty (checked 2026-12-27, before computing)

- OEIS A258885 (primitive weird with 6 distinct prime factors):
  b-file has only 3 terms (1,550,860,550; 44,257,207,676;
  66,072,609,790 — the first and third have a squared odd prime, so
  are outside the present form); entry/Links/comments read directly.
  Its comments give a(4) ≤ 125,258,675,788,784 and
  a(5) ≤ 147,578,947,676,144 (Hasler, citing Amato et al. Table 2).
- Amato–Hasler–Melfi–Parton, arXiv:1803.00324, Table 2: nine
  six-distinct-prime examples, of which exactly the three known
  terms above are ≤ 2^49 and of the present form; the next is
  4,289,395,775,422,432 > 2^49. No completeness claim there.
- OEIS A002975 (primitive weird) b-file: 1161 terms to
  1,590,817,681,408, entry/Links read directly (updated
  2026-12-27); A258884 b-file 24 terms and its Links table 60 terms
  to 494,478,950,216; A258883 b-file 121 terms; A258882, A258401,
  A273815 also read. None contains a census of the present form.
- sen-ltd/weird-numbers (GitHub, Dec 2026): complete census of all
  weird numbers below 2^36; exactly one term of the present form
  below 2^36 (44,257,207,676), reproduced by our code (see
  Verification).
- Zenodo/DataCite API searches 2026-12-27 ("Erdos 470" /
  "primitive weird"): Dec-2026 items concern the 2^k·p·q form,
  odd-weird prime-factor lower bounds and excess bounds; no census
  of the present form located. Erdős Problem a Day #470
  submissions located (PARTIAL 2026-12-06/11, VERIFIED 2026-12-27)
  concern 2^k·p·q criteria and odd weird numbers, not this census.
  teorth/erdosproblems issues searched 2026-12-27: no #470/weird
  census issue located. Negative searches are not a priority proof.

## Method and completeness argument

`code/census470_6.c` enumerates candidates and classifies each
exactly:

1. If n is primitive weird, every proper divisor is deficient: a
   semiperfect proper divisor d would make n semiperfect (scale the
   subset by n/d), a weird proper divisor contradicts primitivity,
   and a perfect divisor is semiperfect. In particular
   m = n/t = 2^k·p·q·r·s is deficient.
2. The program loops over k ≥ 1 and odd primes p < q < r < s with
   m deficient (exact integer test σ(m) < 2m), subject only to
   necessary conditions for n ≤ X and σ(n) > 2n (size bounds
   n > 2^k p^5, n > 2^k p q^4, n > 2^k p q r^3, n ≥ m(s+2), and
   abundancy bounds using q, r, s, t ≥ previous prime + 2, applied
   with a 1−10^-9 safety margin so floating-point error can only
   add candidates, never remove one). For each (k,p,q,r,s), t ranges
   over primes s < t with t ≤ X/m and Δ(n) = σ(m) − t·def(m) > 0,
   i.e. t ≤ (σ(m)−1)/def(m) exactly, where def(m) = 2m − σ(m) > 0.
   (def(m) ≥ 4 since σ(m) ≡ 0 mod 32 and 2m ≡ 0 or 4 mod 8, so
   t < m/2 and t < sqrt(X/2); the prime sieve to 3·10^7 covers
   X = 2^49, and the program aborts if a bound ever exceeds it.)
3. An abundant n is weird iff Δ(n) is not a subset sum of distinct
   divisors of n (standard complement argument; Δ(n) < n here
   since σ(n)/n = (σ(m)/m)(1+1/t) < 2(1+1/t) ≤ 28/13).
   Candidates are certified semiperfect by exhibiting such a subset
   sum via greedy / randomized greedy (fixed seed; success is a
   proof, failure proves nothing). Every candidate not certified
   that way is decided by an exact subset-sum test (bitset DP for
   Δ ≤ 3·10^7, meet-in-the-middle otherwise).
4. A weird candidate is output iff all maximal proper divisors
   n/2, n/p, n/q, n/r, n/s, n/t are deficient (exact σ values).
   Since σ(d)/d is monotone under divisibility, all proper
   divisors are then deficient, so n is primitive.

Run statistics (X = 2^49, 60 shards by k and p-range as listed in
`data/census_2pow49.log`, run under `nice -n 10` on a shared
machine): 672,279,907 abundant candidates with deficient m;
523,460,592 certified semiperfect by greedy, 148,819,308 by
randomized greedy, and the remaining 7 decided by the exact
subset-sum test (all 7 weird, none semiperfect, none
non-primitive); 1,181.1 s total shard CPU time. No candidates at
all for k ≥ 6, and none for k = 1 beyond the saturated range.

## Verification

- `./run.sh` compiles `code/census470_6.c`, re-runs the census at
  X = 2^36 and checks it reproduces exactly the single known term
  of this form below 2^36 (44,257,207,676, consistent with
  sen-ltd's complete census below 2^36 and with A258885), then
  runs the independent Python verifier and its negative controls.
- `code/verify_terms6.py` is a second implementation: for every
  term in `data/terms_2pow49.txt` it rechecks primality
  (deterministic Miller–Rabin), the product, Δ, exact
  non-representability of Δ as a divisor subset sum (Python-integer
  bitset DP), and deficiency of every proper divisor by
  enumeration. Negative controls (Δ off by one, mutated prime,
  wrong-form and semiperfect/abundant inputs) are correctly
  rejected. Result: 7/7 terms OK, 4/4 controls rejected.
- `code/reenumerate6.py` is a third, independent enumeration in
  Python (exact integer bounds only, abundancy pruning by exact
  integer cross-multiplication, no floating point), run at
  X = 2^36 (`data/reenumerate_2pow36.log`): cand=578,201 (same
  candidate count as the C program), 578,200 certified semiperfect
  by greedy/randomized-greedy certificates, and the single
  unresolved candidate is exactly 44,257,207,676. It agrees with
  the C census.
- SHA256SUMS included. To reproduce the full census (single shard;
  the reported run split k/p ranges as in the log):
  `gcc -O2 -o census470_6 code/census470_6.c -lm &&
   nice -n 10 ./census470_6 562949953421312 terms.txt`
  (672,279,907 abundant candidates; 1,181.1 s total shard CPU time
  under `nice -n 10` on a shared machine; the program also accepts
  optional `kmin kmax pmin pmax` arguments for sharding, as used
  for the run reported here.)

## Authorship / disclosure

Signed: David Balsa <davidbp87@gmail.com>. Consent: yes.
AI disclosure: produced with Muse (Meta) Spark 1.3; David authorised
the work and did not personally check the mathematics/code.
No peer review.
