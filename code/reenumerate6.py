#!/usr/bin/env python3
"""Independent re-enumeration (Python) of primitive weird candidates
n=2^k*p*q*r*s*t (p<q<r<s<t odd primes) up to X, for Erdős #470.

Written separately from census470_6.c: plain nested loops with exact
integer bounds only (no floating-point abundancy pruning); t range from
Delta>0 exactly.  Candidates are certified semiperfect by greedy, then
by a vectorised (numpy) randomized-greedy certificate with an
independent RNG, then by exact bitset subset-sum when Delta<=2_000_000;
anything unresolved is reported (expected: exactly the weird terms,
which verify_terms6.py then checks for primitivity).
Usage: reenumerate6.py X
"""
import sys
from bisect import bisect_right
import numpy as np
rng = np.random.default_rng(20261227)

def primes_upto(N):
    sieve = bytearray(b"\x01")*(N+1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(N**0.5)+1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00"*len(sieve[i*i::i])
    return [i for i, v in enumerate(sieve) if v]

def main():
    X = int(sys.argv[1])
    primes = primes_upto(2_000_000)
    cand = greedy_ok = exact_semi = 0
    unresolved = []
    k = 1
    while (1 << k)*3*5*7*11*13 <= X:
        pow2 = 1 << k
        A2num = (1 << (k+1)) - 1
        for pi, p in enumerate(primes):
            if p < 3: continue
            if pow2*p**5 > X: break
            if A2num*(p+1)*(p+3)**4 <= 2*pow2*p*(p+2)**4: break
            for qi in range(pi+1, len(primes)):
                q = primes[qi]
                if pow2*p*q**4 > X: break
                if A2num*(p+1)*(q+1)*(q+3)**3 <= 2*pow2*p*q*(q+2)**3: break
                for ri in range(qi+1, len(primes)):
                    r = primes[ri]
                    if pow2*p*q*r**3 > X: break
                    if A2num*(p+1)*(q+1)*(r+1)*(r+3)**2 <= 2*pow2*p*q*r*(r+2)**2: break
                    for si in range(ri+1, len(primes)):
                        s = primes[si]
                        m = pow2*p*q*r*s
                        if m*(s+2) > X: break
                        if A2num*(p+1)*(q+1)*(r+1)*(s+1)*(s+3) <= 2*m*(s+2): continue
                        sigma_m = A2num*(p+1)*(q+1)*(r+1)*(s+1)
                        defm = 2*m - sigma_m
                        if defm <= 0: continue
                        tmax = min((sigma_m-1)//defm, X//m)
                        ti = bisect_right(primes, s)
                        while ti < len(primes) and primes[ti] <= tmax:
                            t = primes[ti]; ti += 1
                            n = m*t
                            Delta = sigma_m - t*defm
                            cand += 1
                            odd = [1]
                            for pr in (p, q, r, s, t):
                                odd += [d*pr for d in odd]
                            divs = sorted(d*(1 << e) for d in odd
                                          for e in range(k+1))
                            rem = Delta
                            for d in reversed(divs):
                                if d <= rem: rem -= d
                            if rem == 0:
                                greedy_ok += 1; continue
                            divs_desc = divs[::-1]
                            take = rng.integers(0, 8,
                                                size=(len(divs_desc), 512)) != 0
                            rems = np.full(512, Delta, dtype=np.int64)
                            for j, d in enumerate(divs_desc):
                                can = take[j] & (d <= rems)
                                rems = rems - np.where(can, d, 0)
                            if (rems == 0).any():
                                greedy_ok += 1; continue
                            if Delta <= 2_000_000:
                                bits = 1; mask = (1 << (Delta+1)) - 1
                                for d in divs:
                                    if d <= Delta:
                                        bits = (bits | (bits << d)) & mask
                                if (bits >> Delta) & 1:
                                    exact_semi += 1; continue
                            unresolved.append((n, k, p, q, r, s, t, Delta))
        print(f"k={k} cand={cand} unresolved={len(unresolved)}", flush=True)
        k += 1
    print(f"DONE X={X} cand={cand} greedy_ok={greedy_ok} "
          f"exact_semi={exact_semi} unresolved={len(unresolved)}")
    for t in sorted(unresolved):
        print("UNRES", *t)

if __name__ == "__main__":
    main()
