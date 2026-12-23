# Fano repaired-root observer: sharp adaptive fault ladder 3,6,9

23 Dec 2026. Extends [the exact parity quotient and fixed robust budgets](https://github.com/eliottcassidy2000/math/commit/6c8e4aaf74570092887828db6511c7ab5c5b7270) of the 32 one-face Fano repairs. Recover the eight root-star labels, ignoring which legal spoke child was chosen, and allow adversarial lies in distinct raw-edge queries (no physical reread).

**Theorem.** Worst-case adaptive read budgets for 0,1,2 lies are exactly 3,6,9 respectively. These meet the binary sphere counting lower bound for eight targets. Three lies cannot be corrected even with access to every raw pair once.

The previous fixed read budgets were 3,8,13 for 0,1,2 lies, respectively; now the gap is exact. This is a 3+3+3 adaptive quotient law, not a general statement about Rule 30 or arbitrary Fano palettes.

## Lower bounds

Choose exactly one selector from each of the eight root stars. For a depth-h binary adaptive decision tree, pad short branches with arbitrary extra queries (there are 21 distinct physical bits). With a fixed candidate selector, every choice of <=e lie positions in the h steps yields a distinct transcript: at the first differing lie position, the preceding path and query agree, while the answer differs. Transcript sets for different root labels must be disjoint. Thus
    8 sum_{j=0}^e binom(h,j) <= 2^h.
For e=0 this forces h>=3; e=1 forces h>=6 (h=5 gives 48>32); e=2 forces h>=9 (h=8 gives 296>256). For e=3 there exist two different roots with actual selectors at Hamming distance exactly six, by the previous cross-star census. Choose a 21-bit reply word halfway between them on those six differing positions. It lies within three lies of each; any no-reread procedure sees a common transcript consistent with both different stars, even if adaptive. Thus no solution for e>=3.

## Exact adaptive upper bound

Keep the named 32 fine selectors, with their eight-root partition. Let A_i be the candidates which have consumed exactly i lies in the transcript. Along a no-reread path these sets are disjoint. For query j and answer bit q let M be the candidates having true bit q. Update
    A'_0=A_0 intersection M
    A'_i=(A_i intersection M) union (A_(i-1) minus M).
A state succeeds when all remaining candidates have the same root, regardless of fine state. The capacity prune above generalizes: for each root with any surviving candidate, use one candidate having the fewest consumed lies, and sum its remaining transcript volume. If this exceeds 2^h, no tree can succeed. This is a valid lower bound, not a heuristic estimate from total fine states.

With exactly 32 masks, the memoized recurrence below chooses any unread edge such that both answer successors succeed. It certifies depth6 for one lie and depth9 for two lies. With volume-pruned candidate ordering, the one-lie tree search visited 57 nonterminal states and the two-lie search 7,362 states in hosted JS. The Python replay constructs the same existence certificate (choice ties may affect search-node counts).

```python
from itertools import combinations
from math import comb
from functools import lru_cache
E=list(combinations(range(7),2)); I={e:i for i,e in enumerate(E)}
roots=[(1356005,0),(865415,1),(422541,3),(408880,6)]
S=[]
for x,a in roots:
    for y in (x,x^((1<<21)-1)):
        S.append([y]+[y^(1<<I[tuple(sorted((a,b)))]) for b in (2,4,5)])
V=sum(S,[]); mask=[sum((x>>j&1)<<i for i,x in enumerate(V)) for j in range(21)]
FULL=(1<<32)-1; root=[15<<(4*i) for i in range(8)]
def prove(e,h0):
    def score(A,h):
        s=r=0
        for m in root:
            for i,a in enumerate(A):
                if a&m:
                    r+=1
                    s+=sum(comb(h,j) for j in range(min(h,e-i)+1))
                    break
        return s,r
    @lru_cache(None)
    def win(A,used,h):
        s,r=score(A,h)
        if r<=1: return True
        if h==0 or s>1<<h:return False
        opts=[]
        for j,m in enumerate(mask):
            if used>>j&1:continue
            succ=[]; valid=True; cost=0
            for q in (0,1):
                M=m if q else FULL^m
                B=tuple((a&M)|(A[i-1]&~M if i else 0) for i,a in enumerate(A))
                z,_=score(B,h-1)
                if z>1<<(h-1):valid=False;break
                succ.append(B);cost=max(cost,z)
            if valid:opts.append((cost,j,succ))
        for _,j,(A0,A1) in sorted(opts):
            if win(A0,used|1<<j,h-1) and win(A1,used|1<<j,h-1):return True
        return False
    return win((FULL,)+(0,)*e,0,h0)
assert prove(1,6) and prove(2,9)
assert not prove(1,5) and not prove(2,8)
```

The zero-lie strategy is the explicit three-bit projection of the parity register from the previous note. Every step in the recursion keeps the physical raw-edge identity; no artificial repeated query or noiseless checksum is introduced.

## Interpretation

The root/child distinction is decisive: with one wrong reply and six adaptive reads we can still identify the root star, using the same worst-case count as identifying the full fine selector with no lies. The root code is protected at the exact binary volume bound for up to two errors. At the third-error threshold the actual inter-star Hamming distance, not the global information dimension, blocks recovery.
