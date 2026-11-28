"""Least quadratic non-residue n(p) for every odd prime p <= N.

Usage:  python3 nonresidue_search.py N      (e.g. 1e9)

Method: a segmented sieve of Eratosthenes produces the primes; for p > 400,
n(p) is found by testing the primes q = 2, 3, 5, ... in turn, evaluating the
Legendre symbol (q/p) through quadratic reciprocity and its supplement.
Primes p <= 400 are handled by direct modular exponentiation.
Output: histogram of n(p) and the list of record-setting primes.
"""
import sys
import numpy as np

SEGMENT = 5 * 10**7          # width of each sieving block
QMAX = 400                   # candidate non-residues q are primes below this


def small_primes(m):
    s = np.ones(m + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(m**0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def legendre_table(q):
    """t[a] = (a/q) for an odd prime q and a = 0, ..., q-1."""
    t = -np.ones(q, dtype=np.int8)
    t[0] = 0
    for x in range(1, q):
        t[(x * x) % q] = 1
    return t


def brute_least_nonresidue(p):
    for n in range(2, p):
        if pow(n, (p - 1) // 2, p) == p - 1:
            return n


def least_nonresidue(P, qs, tables):
    """Vectorised n(p) for an array P of primes > QMAX, via reciprocity."""
    res = np.zeros(len(P), dtype=np.int32)
    p_is_3_mod_4 = (P % 4 == 3)
    p_mod_8 = P % 8
    for q in qs:
        open_ = (res == 0)
        if not open_.any():
            break
        if q == 2:
            non_res = (p_mod_8 == 3) | (p_mod_8 == 5)       # (2/p) = -1
        else:
            sym = tables[q][P % q].astype(np.int8)           # (p/q)
            if q % 4 == 3:                                   # (q/p) = (p/q)(-1)^{(p-1)(q-1)/4}
                sym = np.where(p_is_3_mod_4, -sym, sym)
            non_res = (sym == -1)
        res[open_ & non_res] = q
    return res


def main(N):
    base = small_primes(int(N**0.5) + 1)
    qs = [int(q) for q in base[base < QMAX]]
    tables = {q: legendre_table(q) for q in qs if q != 2}
    hist, records, best, total, unresolved = {}, [], 0, 0, 0
    lo = 3
    while lo <= N:
        hi = min(lo + SEGMENT, N + 1)
        seg = np.ones(hi - lo, dtype=bool)
        for q in base:
            q = int(q)
            if q * q >= hi:
                break
            seg[max(q * q, ((lo + q - 1) // q) * q) - lo::q] = False
        P = (np.nonzero(seg)[0] + lo).astype(np.int64)
        P = P[P % 2 == 1]
        if lo == 3:                                          # p <= QMAX: brute force
            small = P[P <= QMAX]
            P = P[P > QMAX]
            n_small = np.array([brute_least_nonresidue(int(p)) for p in small])
        res = least_nonresidue(P, qs, tables)
        unresolved += int((res == 0).sum())
        if lo == 3:
            P, res = np.concatenate([small, P]), np.concatenate([n_small, res]).astype(np.int32)
        for v, c in zip(*np.unique(res, return_counts=True)):
            hist[int(v)] = hist.get(int(v), 0) + int(c)
        total += len(P)
        run = best
        for i in np.nonzero(res > best)[0]:                  # running maxima
            if res[i] > run:
                run = int(res[i])
                records.append((int(P[i]), run))
        best = run
        lo = hi
    return hist, records, total, unresolved


if __name__ == "__main__":
    N = int(float(sys.argv[1]))
    hist, records, total, unresolved = main(N)
    print("odd primes <= N:", total, " unresolved:", unresolved)
    print("histogram:", dict(sorted(hist.items())))
    print("records:", records)
