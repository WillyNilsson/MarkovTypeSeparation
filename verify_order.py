"""Exhaustive integer checks of the combinatorial inequalities in the quantitative order appendix.

This is a finite collection of stress tests, not a proof of the probabilistic lemma.
All sizes are unnormalized. H is independently computed by dynamic programming
over subsets of the positions, without using RSK, Greene or concavity.
"""
from functools import lru_cache
from itertools import product


@lru_cache(maxsize=None)
def profile(word):
    if not word:
        return (0,)
    n = len(word)
    chains = []
    for mask in range(1, 1 << n):
        s = tuple(x for j, x in enumerate(word) if mask >> j & 1)
        if all(x < y for x, y in zip(s, s[1:])):
            chains.append(mask)
    covered = {0}
    H = [0]
    for _ in range(n):
        covered |= {mask | c for mask in covered for c in chains}
        H.append(max(mask.bit_count() for mask in covered))
        if H[-1] == n:
            break
    d = [v - u for u, v in zip(H, H[1:])]
    assert all(x >= y >= 0 for x, y in zip(d, d[1:]))
    return tuple(H)


def h(word, k):
    H = profile(word)
    return H[min(len(H)-1,k)]


def lam(word,k):
    return h(word,k) - h(word,k-1)


def cut_terms(word,k,a):
    low = tuple(x for x in word if x <= a)
    high = tuple(x for x in word if x > a)
    return max(0, lam(word,k) - h(low,1)), h(word,k) - h(high,k)


def check_word(word, letters):
    m=len(word)//2
    L,Z=word[:m],word[m+1:]
    alphabet = range(letters+1)
    # Check every cut and adjacent pair. The product estimate follows
    # because the product of capped a,b is <= cap * min(a,b).
    for k in range(1,m+2):
        d=h(L,k)+h(Z,k)+1-h(word,k)
        aa=[cut_terms(L,k,j)[0] for j in alphabet]
        bb=[cut_terms(Z,k,j)[1] for j in alphabet]
        assert min(a+b for a,b in zip(aa,bb)) <= d
        assert all(min(a,b)<=d for a,b in zip(aa,bb[1:]))
        assert aa[-1]==0 and bb[0]==0
        for w in (Z,Z[::-1]):
            delta=lam(w,k)-lam(w,k+1)
            for right in alphabet:
                for left in range(right,letters+1):
                    assert delta <= cut_terms(w,k,right)[0]+cut_terms(w,k,left)[1]
    # Check the majorization and quadratic potential step with the root.
    pa=[lam(word,k) for k in range(1,len(word)+1)]
    avg=[lam(L,k)+lam(Z,k)+(k==1) for k in range(1,len(word)+1)]
    assert all(sum(pa[:j])<=sum(avg[:j]) for j in range(len(word)+1))
    assert sum(x*x for x in pa) <= sum(x*x for x in avg)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    for n,letters in [(3,4),(5,4),(7,3),(9,2)]:
        for word in product(range(1,letters+1),repeat=n):
            check_word(word,letters)
        print(f"Checked {letters**n} words of length {n} on {letters} letters.")
    print("All checks passed.")
