# Exact five-point cyclic triple Gram obstruction (pass 146)

Directory 000085: operational technology excluded. Independent finite exact extension of [odd wall minimality](https://github.com/eliottcassidy2000/math/commit/546a6011d41d9915986ddf67255221271eb8b207). For k=3 full subset-orbit bank, n>=6 Golomb labels, t=e^(−2s). Any 4-point submatrix is strictly positive definite for 0<t<1. A negative five-point principal minor exists iff t>tau, where tau=.9034081920188715... is the unique root in (0,1) of

    P(t)=1+4t+5t²−6t⁴−6t⁵−2t⁶.

The only negative five-point adjacency type is the banner, a square with one pendant edge. Concrete mask labels (zero-based):
{0,1,2}, {0,1,3}, {0,2,4}, {0,3,4}, {1,2,5}.
Edges of close-overlap graph: 01,02,04,13,23. Matrix K has diagonal1, entry t for graph edge and t² otherwise. Determinant=(1−t)^4 P(t).

## Exact finite certificate
For npoints=2,3,4 enumerate ALL 2^binom(npoints,2) graphs. For 5 points enumerate feasible overlap graphs by normalized ground-label recursion: start with triple (0,1,2); given existing labels 0..m−1 choose any distinct triple using those and any initial segment of new labels m,m+1,m+2, reject repeated triples. Ground renaming can always make new labels consecutive, so this covers every ordered family of five triples over any universe. Count normalized branches 440,461; distinct labeled adjacency graphs 959. The following pseudocode supplies an exact integer replay, not a floating-point determinant test:

```
S = set()
visit(prefix, m):
    if len(prefix)==5:
        S.add(edge_mask(pair overlap >=2)); return
    for a in 0..m:
      for b in a+1 .. max(m,a+1):
        for c in b+1 .. max(m,b+1):
          T={a,b,c}
          if T not in prefix:
             visit(prefix+[T], max(m,c+1))
visit([{0,1,2}],3)
assert len(S)==959

poly(mask,n):
    E_ii=0; E_ij=1 if edge else 2
    C=zero integer array length 2*n+1
    for permutation pi:
        C[sum_i E_i,pi(i)] += sign(pi)
    strip trailing zeros
    repeat n-1 times:
        C <- prefix sums of C except last coefficient
        # exact division by (1-t); last remainder zero
        strip trailing zeros
    d=degree(C)
    Q_j=sum_{i<=j} C_i * binom(d-i,j-i)
    return C,Q
```

Q is (1+z)^d C(z/(1+z)), so positive integer coefficients verify positivity on 0<t<1. All 2/3/4 point graphs pass. Among 959 five-point graphs, 899 have all Q coefficients nonnegative (constant one); 60 have exactly the same reduced C=P and Q=[1,10,40,80,79,28,-4]. These 60 are precisely the labeled banners (5 choices of pendant neighbor,4 for leaf,3 choices of opposing square vertex, remaining adjacent vertices an unordered pair =>60). No mixed sign exception remains. Q has one sign change and negative leading coefficient, hence exactly one positive z-root by Descartes/continuity. The corresponding t-root tau stated above is numerical only for orientation; polynomial specifies it exactly. All smaller minors strictly positive, so the determinant sign exactly decides failure of each five-point matrix, including PSD at equality.

All 5-graphs were not assumed realizable: K2,3 for example would give a different negative threshold but cannot be induced by five distinct 3-subsets. This is a concrete case in which ignoring the actual overlap geometry creates a false early Gram obstruction.

## Atlas roots
- [Book parity fiber penalty](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-cap-parity-block-and-fiber-penalty-obstructions.md): a graph-like local pattern must have actual named set realizations.
- [Brier mask feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier-erasure-mask-feedback-packing.md): a chosen observer mask is not its abstract bank.
- [Affine interval syndromes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndromes-and-must-hit-intervals.md): the five-site nonlinear clause is an example of smallest realizable obstruction.

Gauss's binary 2x2 rank-distance minimal five/six Gram witness motivated asking for the smallest actual cyclic triple obstruction rather than just the large-bank eigenvalue. At t close to 1/2 the smallest is8; the exact five-point region is now closed here. Six/seven-point intermediate thresholds remain to be classified.
