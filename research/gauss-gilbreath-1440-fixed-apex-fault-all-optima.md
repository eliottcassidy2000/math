# Exact fixed apex readouts at every repeated-query fault budget

**Status: proved finite certificate for the 1440 witness.** Let t be the number of silent lies and e the number of announced erasures, counted over reports rather than over named columns. Repetitions are allowed. On the 152 successful tapes, the exact fixed budget for apex only, even with arbitrary integer offsets and nonlinear decoding, is

    7d,   d=2t+e+1.

All optimal fixed banks, modulo querying the same residue at the same prime, number exactly **(d+1)^3**. At one lie and no erasure this is 21 reads with 64 optimal banks. This classifies fixed banks, not the adaptive budget (the [separate adaptive one-lie result](https://github.com/eliottcassidy2000/math/blob/8d9ae3770eb9887818d1855ae0745ba6cb4eab4b/research/hardy-gilbreath-1440-apex-one-lie-thirteen-adaptive-probes.md) gives 13 switch-site reads).

## Seven disjoint constraints and four forced groups

The distance of opposite-apex answer strings must be at least d. Otherwise erase at most e disagreements and split up to 2t remaining ones between two competing explanations. This also proves sufficiency. A pair of successful tapes that differ at only one named prime p, between residues a and b, is distinguished only by the probes (p,a) and (p,b). Use the following seven pairs, named by the switch words of the tapes:

| words | prime | two residues |
|---|---:|---|
| 0,4 | 29 | 15,18 |
| 0,8 | 23 | 16,19 |
| 0,64 | 31 | 4,7 |
| 1,17 | 19 | 9,12 |
| 2,3 | 41 | 2,5 |
| 2,18 | 43 | 36,39 |
| 32,34 | 43 | 11,14 |

All groups are disjoint. Each costs at least d, and equality spends no probes outside them. The following opposite-apex pairs then force all d reads in the indicated column, in this order:

| words | only remaining useful test | other useful columns excluded |
|---|---|---|
| 0,1 | (19,9) | (19,6) outside the groups |
| 0,16 | (41,2) | (19,6),(41,30) outside; (19,12) already unused |
| 0,19 | (43,39) | (13,2),(13,6),(19,5),(19,6),(41,30),(43,30) outside; (41,5) already unused |
| 0,32 | (43,11) | (13,2),(13,10),(43,30) outside |

The three remaining groups (23,29,31) each have two complementary choices, so may split their d reads in d+1 ways each. Every such split works: the [clean fixed XOR readout](https://github.com/eliottcassidy2000/math/blob/28ef79501df9e033592ca7367a5edf64eb0ad480/research/gauss-gilbreath-1440-single-divisibility-apex-budget.md) reads the four forced columns and either member of each complementary group. For opposite apexes, at least one of those seven group answers disagrees, and its d probes all disagree, independently of the split.

## Tape receipts

The following checks verify the claims directly using M and P from the [successful tape constructor](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md).

```python
T={
 0:(2,6,16,15,4,30,30), 4:(2,6,16,18,4,30,30),
 8:(2,6,19,15,4,30,30),64:(2,6,16,15,7,30,30),
 1:(2,9,16,15,4,5,30), 17:(2,12,16,15,4,5,30),
 2:(6,5,16,15,4,2,36), 3:(6,5,16,15,4,5,36),
 18:(6,5,16,15,4,2,39),32:(10,6,16,15,4,30,11),
 34:(10,6,16,15,4,30,14),16:(2,12,16,15,4,2,30),
 19:(6,5,16,15,4,5,39)
}
# Word 1 has distinct successful tapes; use its 41=30 tape in the forcing row.
T1=(2,9,16,15,4,30,30)
assert T1 in M[1] and all(q in M[w] for w,q in T.items())
def cuts(a,b,Q=T):
    assert (a^b).bit_count()%2
    return {(p,r) for p,x,y in zip(P,Q[a],Q[b]) if x!=y for r in (x,y)}
G=[cuts(a,b) for a,b in ((0,4),(0,8),(0,64),(1,17),(2,3),(2,18),(32,34))]
U=set.union(*G)
assert len(U)==14 and all(len(g)==2 for g in G)
for b,c in ((1,(19,9)),(16,(41,2)),(19,(43,39)),(32,(43,11))):
    Q=T|{1:T1}
    assert cuts(0,b,Q)&U=={c}
    U-=next(g-{c} for g in G if c in g)
```

The seven disjoint disagreements are a matching in the dual readout geometry. The binary/tournament [routed strip](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) keeps a marked report on each lane; the [integral gluing rule](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/05-knowledge/results/pants_boundary_holonomy_20261011b.md) explains why four boundary reports are then forced in order. No prime occurrence or general Gilbreath claim follows.
