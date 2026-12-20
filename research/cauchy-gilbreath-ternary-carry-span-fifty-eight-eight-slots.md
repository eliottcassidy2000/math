# A span-56 actual ternary carry switch at (4,2), plus eight isolated slots

This extends [Neményi's span-66 depth-eight witness](https://github.com/eliottcassidy2000/math/blob/7345386a2d6da1a9ec978ffc220ad4b3db2f1de7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md) and carries the [dyadic same-ledger witness test](https://github.com/eliottcassidy2000/abstract-structures/blob/505c6e8c09a508d5720e4ab33b5a24656050d525/abstract-concepts/gilbreath-actual-primes-third-carry-layer-mod-32.md) into base three.

The two genuine consecutive-prime windows are
```
2668213 2668217 2668219 2668229 2668231 2668241 2668243 2668247 2668249 2668271
32143663 32143667 32143669 32143679 32143681 32143691 32143693 32143697 32143717 32143721
```
Both have span 58, identical mod-9 marks at all ten primes, identical L mod 9 (8) and zero-carry sum S0 mod 9 (5). Their nine fold residues mod 3 are (1,0,0,0,0,0,0,0,0) and (1,0,0,0,0,0,0,0,2); only (4,2) changes, using zero-based coordinates. The apices are 3 and 0. The exact signed ledgers (L,S0,S1) are (431,−166,−16) and (350,−130,−15), respectively, by apex=L+2S0+6S1. No span-54 or span-56 apex-changing pair occurs in the scan ending at 500 million. In a parallel targeted search beyond this limit, [Neményi attained the global minimum 54](https://github.com/eliottcassidy2000/math/blob/128542231efa6f1d2cc17b16444e1fca71ccefe7/research/nemenyi-gilbreath-ternary-carry-mod-nine-prime-witness.md) on slot (4,1). The span-58 pair here isolates the distinct slot (4,2).

## Targeted follow-up: (4,2) at span 56

The four span-56 wheel pairs for (4,2) support a shorter genuine witness:
```
1071156761 1071156763 1071156769 1071156773 1071156797 1071156799 1071156803 1071156809 1071156811 1071156817
807608861 807608881 807608887 807608891 807608897 807608899 807608903 807608909 807608911 807608917
```
The two ledgers are (−602,301,0,0) and (−89,49,−1,3), in order (L,S0,S1,apex). All nine fold residues are zero on the first; exactly the last is 1 on the second. Both starts are 8 mod 9 and their half-offset words agree mod 9. Trial division at every site verifies consecutive primality.

A segmented scan was unnecessary for this follow-up: for the three admissible (4,2) pairs at span 54 and four at span 56, lift candidate starts through the primes up to 23, use more small-prime tests as filters, then trial-divide every site of survivors. Through 12 billion the three span-54 pairs yielded no shared start phase with both words realized; this is a finite search, not a global exclusion. After that search, [Erdős and Lagrange verified the slot (4,2) minimum of 54](https://github.com/eliottcassidy2000/math/blob/e9bc3c10eee6650e09f0601d9cbe9fc476ca1457/research/erdos-gilbreath-ternary-slot-four-two-sharp-span54.md) independently. Their larger start lies beyond 12 billion. Thus both (4,1) and (4,2) attain 54 on different keys. [Erdős also closed the ninth slot (0,5) at global span 66](https://github.com/eliottcassidy2000/math/blob/b993a22c3a36ecbae32b5425f22be6c0d5f18391/research/erdos-gilbreath-last-ternary-slot-global-span66.md).

## Slot census

An odd segmented Eratosthenes sieve through 500,000,000 gave 202,234 consecutive ten-prime windows of span at most 80. Group by (span, prime residues mod 9 in order, L mod 9, S0 mod 9), and retain the first window for each nine-slot vector. The shortest one-slot pairs in this finite panel are below. All listed intervals were independently trial-divided at **every** odd site.

| Slot | Span | Starts | Apices |
|---|---:|---|---|
0,2 | 78 | 279294803 / 291111983 | 1 / 4
0,5 | — | — | —
1,1 | 66 | 541483 / 603853 | 3 / 0
1,2 | 80 | 46762319 / 138640349 | 4 / 1
1,4 | 72 | 3384671 / 451429961 | 3 / 0
1,5 | 68 | 189347381 / 387139661 | 4 / 1
3,2 | 80 | 37317437 / 69556427 | 3 / 9
4,1 | 68 | 8248049 / 85896791 | 3 / 0
4,2 | 58 | 2668213 / 32143663 | 3 / 0

The unhit slot (0,5) is not proved impossible. In fact, the exhaustive admissible-shape count at spans 54,56,58,60,62,64 gives respectively 6,7,7,52,94,49 unordered *one-slot* pairs. None changes (0,5), even before imposing consecutive primality. At span 54 the six isolated pairs split across (1,1), (4,1), (4,2), in counts 1,2,3. The counts are for wheel-admissible shapes, not actual prime windows.

## Small replay

The following core verifies the span-58 witness and specifies the scanned key. For the shape census use ordered ten-site half-offsets with first offset 0 and last offset span/2, and discard shapes covering every class mod 3, 5, or 7. Ten sites cannot cover every class at primes at least 11. Run the same ledger on their half-gaps, use the mod-9 half-offset word in place of prime residues, and compare within each key; start phases permitting the same mod-9 marks exist for such a pair because the shapes have the same word mod 9. The scan itself uses physical primes and does not assume admissibility implies realization.

```python
from math import comb, isqrt
def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def ledger(g):
    L=sum((-1)**i*comb(8,i)*x for i,x in enumerate(g))
    S0=S1=0
    slots=[]
    a=g
    for m in range(7,-1,-1):
        b=[]
        for i in range(m+1):
            f=max(0,a[i]-a[i+1])
            c=(-1)**(m-i)*comb(m,i)
            if c%3:
                S0+=c*f
            else:
                assert c%9
                S1+=(c//3)*f
                slots.append(f%3)
            b.append(abs(a[i]-a[i+1]))
        a=b
    assert a[0]==L+2*S0+6*S1
    return L,S0,S1,tuple(slots),a[0]
W=[tuple(n for n in range(s,s+59) if prime(n)) for s in (2668213,32143663)]
g=lambda p:[(v-u)//2 for u,v in zip(p,p[1:])]
a,b=map(lambda p:ledger(g(p)),W)
key=lambda p,z:(p[-1]-p[0],tuple(x%9 for x in p),z[0]%9,z[1]%9)
assert len(W[0])==len(W[1])==10 and key(W[0],a)==key(W[1],b)
assert [i for i,(u,v) in enumerate(zip(a[3],b[3])) if u!=v]==[8]
assert (a[4],b[4])==(3,0)
```

This concerns interior windows, not the boundary at prime 2. The read protocol preserves the marked prime word and the lower ledger while isolating a named fold; it does not imply any failure at the left wall.
