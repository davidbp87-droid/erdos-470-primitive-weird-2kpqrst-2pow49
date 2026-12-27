#!/usr/bin/env python3
"""Independent verifier for primitive weird numbers n=2^k*p*q*r*s*t.
Second implementation: deterministic Miller-Rabin, exact Python-int
bitset subset-sum for Delta, deficiency of EVERY proper divisor by
enumeration. Usage: verify_terms6.py terms.txt [X]
"""
import sys
from itertools import combinations

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def divisors(k, odd):
    base = [1]
    for p in odd:
        base += [d*p for d in base]
    return sorted(d*(1 << e) for e in range(k+1) for d in base)

def sigma_of(k, odd):
    s = (1 << (k+1)) - 1
    for p in odd: s *= (p+1)
    return s

def check(n, k, odd, Delta):
    assert k >= 1 and len(odd) == 5 and odd == sorted(odd) and len(set(odd)) == 5
    assert all(is_prime(p) and p % 2 == 1 for p in odd), "primality/form"
    assert (1 << k) * odd[0]*odd[1]*odd[2]*odd[3]*odd[4] == n, "product"
    sig = sigma_of(k, odd)
    assert sig - 2*n == Delta and Delta > 0, "Delta/abundant"
    divs = divisors(k, odd)
    assert divs[-1] == n and len(divs) == (k+1)*32
    # exact subset-sum: can Delta be formed from distinct divisors?
    bits = 1
    mask = (1 << (Delta+1)) - 1
    for d in divs:
        if d <= Delta:
            bits = (bits | (bits << d)) & mask
    assert not (bits >> Delta) & 1, "Delta representable: semiperfect, not weird"
    # every proper divisor deficient (hence primitive: no weird/perfect/
    # semiperfect proper divisor can exist among deficient numbers)
    # sigma(d) from factorisation of d: d = 2^e * prod_{i in S} odd[i]
    for e in range(k+1):
        for r in range(6):
            for S in combinations(range(5), r):
                if e == k and r == 5: continue
                d = (1 << e)
                sd = (1 << (e+1)) - 1
                for i in S:
                    d *= odd[i]; sd *= (odd[i]+1)
                assert sd < 2*d, f"proper divisor {d} not deficient"

def main():
    path = sys.argv[1]
    X = int(sys.argv[2]) if len(sys.argv) > 2 else None
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        v = list(map(int, line.split()))
        rows.append(v)
    ns = [r[0] for r in rows]
    assert ns == sorted(ns) and len(set(ns)) == len(ns), "sorted/unique"
    if X is not None:
        assert all(n <= X for n in ns), "bound"
    for n, k, p, q, r, s, t, Delta in rows:
        check(n, k, [p, q, r, s, t], Delta)
    print(f"verify_terms6: {len(rows)}/{len(rows)} terms OK")
    # negative controls: each must be rejected
    bad = []
    if rows:
        n, k, p, q, r, s, t, Delta = rows[0]
        bad.append((n, k, [p, q, r, s, t], Delta+1))          # wrong Delta
        bad.append((n, k, [p, q, r, s, t+2], Delta))          # mutated prime/product
        bad.append((70, 1, [5, 7, 11, 13, 17], 999))          # wrong form/product
    # semiperfect abundant control: 2^2*3*5*7*11*13 abundant? check via Delta
    k, odd = 2, [3, 5, 7, 11, 13]
    n = (1 << k) * 3*5*7*11*13
    bad.append((n, k, odd, sigma_of(k, odd) - 2*n))
    rejected = 0
    for args in bad:
        try:
            check(*args)
        except AssertionError:
            rejected += 1
    assert rejected == len(bad), f"negative controls: {rejected}/{len(bad)} rejected"
    print(f"negative controls: {rejected}/{len(bad)} correctly rejected")
    print("ALL CHECKS PASS")

if __name__ == "__main__":
    main()
