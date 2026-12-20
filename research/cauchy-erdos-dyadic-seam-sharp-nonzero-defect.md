# Sharp nonzero signed defect at a four-label dyadic seam

[Universal leading cancellation](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) leaves one signed origin coefficient. [Kaczynski's exact zero language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) and [Euler's accumulation theorem](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) classify exact cancellation. Here is the sharp stability threshold for the same test.

For minimal fractional depth m≥7, the smallest **positive** value of |xD|/(2 sum x), where x is the nonzero common-prefix carry row and D is Euler's signed column, is
```
e = (2/3)^(m−4)
minimum = 3e/(5+6e).
```
The unique marked seam attaining it is **1/2 + 3·2^(−m)**. The normalization is by prefix-row weight, not by the sum of two inward zoomed masses. In particular the normalized signed defect approaches zero along this dyadic ladder at scale (distance to 1/2)^log₂(3/2). Exact sparsity of the balanced seams does not imply a fixed relative margin.

## Proof

Use the oriented row (u,v,w), with A:(4u,6v,v), B:(v,4(u+w),4u). Marked starts, scaled by 1/4, are (1,0,0), (0,1,1), (0,1,0), and the empty row. The score is |2u−3v+2w|/(u+v+w), because reordering preserves the row sum and changes Euler's signed form only by sign and the factor 2. Write L=m−2 for the number of letters. Use Kaczynski's invariant normalized region 0≤t=u/v≤3/2, 0≤s=w/v≤1, t+s≥1/6. Before entry the nonzero rays are pure u and pure v; any nonzero score on those rays exceeds 4/23. A takes a pure-v ray into (0,1/6); B takes a pure-u ray into (0,1).

Three descriptions separate the low score from all other cases:

1. After a final A applied inside the region the signed score in magnitude is (16−8t)/(7+4t)≥4/13. Applying the final A to a pure ray also gives a larger score.
2. For a final run of j≥2 switches after a repeat inside the region, the row at the start of the run is proportional to (6t,6,1). For j=2,3,4,5, compute signed numerator and denominator at t=0 and 3/2. The pairs at the two ends are respectively (-16,52) and (-376,232), (-256,152) and (-112,584), (-64,368) and (-2080,2240), (-1280,1440) and (-6464,6048). The ratios at each fixed j have constant negative sign and interpolate monotonically between the two values. Their magnitudes are at least 4/23. After six switches, the three basis-vector signed numerator/denominator pairs are (-640,1600), (-576,512), (-896,832). All have magnitude at least 2/5 with the same sign, so any number of extra switches retains that bound by applying the last six to a nonnegative row. If entry was at (0,1) and there was no repeat inside the region, the first six signed rates, for j=0,…,5 after entry, are -1/2, -2, 1/3, -14/13, -9/8, -2/5. If entry was by A from the pure-v ray, use t=0 on the previous repeat calculation.
3. Only a single final B after a repeat can now beat 4/23. Just before this last B, s=1/6 and the score after it is 4t/(5/3+8t), strictly increasing for t>0. The score is zero when t=0, so only positive u matters. Let k be the position of the most recent B *prior* to the last B. A positive u/v after that earlier B is necessary: the only start with u>0 has v=0 and cannot yield positive u/v by repeats alone. There are L−k−1 repeats after position k and before the final B. For k=1,2,3 the smallest positive u/v just after a position-k B is respectively 1/4, 1/4, 1/8. These small cases are verified below. For k≥4 it is at least 1/10 from the invariant region's t+s≤5/2. A pre-entry B has either u or v zero and is ineligible. Compare at fixed L by rescaling each of these bounds by (3/2)^(k−1). The first is uniquely smallest: the next bounds are 3/8, 9/32 and ≥27/80. At k=1 only the (0,1,1) start attains a positive ratio. Therefore the unique minimum in this case is at B A^(L−2) B from (0,1,1), which has t=(1/4)(2/3)^(L−2) immediately before the final B.

The resulting score equals the displayed formula, and for L≥5 it is strictly less than 4/23. The bits are 1, then L−1 zeros, then 1, then the final split bit 1, giving exactly the stated coordinate. The family tends to 1/2, one of Euler's accumulation points. This is a statement in the reference omission-host model, not about unrestricted Erdős problems.

## Short replay (Python)

```python
from fractions import Fraction as Q
def A(r):
    u,v,w=r
    return 4*u,6*v,v
def B(r):
    u,v,w=r
    return v,4*(u+w),4*u
R=[(1,0,0),(0,1,1),(0,1,0)]
for expected in (Q(1,4),Q(1,4),Q(1,8)):
    last=[B(r) for r in R]
    assert min(Q(u,v) for u,v,w in last if u*v)>0
    assert min(Q(u,v) for u,v,w in last if u*v)==expected
    R=[A(r) for r in R]+last
starts=[(1,0,0),(0,1,1),(0,1,0)]
R=[(r,i,'') for i,r in enumerate(starts)]
for L in range(16):
    if L>=5:
        out=[(Q(abs(2*u-3*v+2*w),u+v+w),i,s)
             for (u,v,w),i,s in R if 2*u-3*v+2*w]
        e=Q(2,3)**(L-2)
        best=3*e/(5+6*e)
        assert [z for z in out if z[0]<=best]==[(best,1,'B'+'A'*(L-2)+'B')]
    R=[(f(r),i,s+a) for r,i,s in R for f,a in ((A,'A'),(B,'B'))]
```

## Historical crosswalk and novelty

- [March Fibonacci mode words](https://github.com/eliottcassidy2000/math/commit/6b1cec638786ef21c2d6d9bd81426818f7cd80ee): a short apparent complexity law need not persist. Here the global positive-margin minimizer follows from the last-run bounds, not from extending a shallow word census.
- [Summer factorial suffix carry automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce): keep a carry state through a long suffix. Here retaining a small positive coordinate, rather than just zero/nonzero acceptance, exposes the 2/3 ratio.
- [Autumn bounded-incomparability transfer contraction](https://github.com/eliottcassidy2000/math/commit/a10821a96a58547e0cd7c5496e380846dbc1eeac): isolate the contraction while the local word is fixed. Unlike uniform contraction, one repeat-run contracts the specific defect and an extra switch costs enough to lose extremality.
- [Atlas: missed interaction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): retaining the scalar detects imbalance exactly, but the present bound quantifies the required precision. For a Gilbreath transfer, a binary distinction would still require an independent absolute scale or adjacency condition. The word count alone does not provide one.

## The same minimizer for the actual side-mass imbalance at fine zoom

[Shannon](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/8d173abb547683bca0c7abf15d69564a52c57eec/research/gauss-erdos-omission-sharp-near-balance.md) independently give the closest word under other normalizations. [Hadamard's zoom calculation](https://github.com/eliottcassidy2000/math/blob/c2552af547cebac480b055e5250694243b73d0bb/research/hadamard-erdos-balanced-seam-common-zoom-and-mass-spectrum.md) identifies both column reads needed for normalization by the **actual total mass** at extra zoom k≥2. Let λ=(27/13)(2/3)^k. Write g=2u−3v+2w, b=16u+4v and a=4u+6v+4w for the common leading coefficient and the *sum* of origin coefficients, respectively. In a radius 2^(−m−k) around the seam, the absolute bias of left versus right (equivalently, the conditional expectation's absolute value for the sign of the side) is

```
|mass(R)−mass(L)| / (mass(R)+mass(L)) = 2λ|g|/(2b+λa).
```

At every m≥9 and every k≥2 the unique smallest positive bias is still at 1/2+3·2^(−m). Its exact value is

```
8λ t / [112/3 + 32t + λ(8+40t)],   t=(1/4)(2/3)^(m−4).
```

Indeed, after the final B in case 3 the output is proportional to (1,4t+2/3,4t), so the formula is strictly increasing in t. Elsewhere a nonzero normalized row score at least 4/23 gives bias at least λ(8/23)/(32+6λ), since b≤16 sum(x), a≤6 sum(x). Now λ≤12/13, t≤8/243 and 8t/(112/3)≤4/567 < (8/23)/(32+72/13). Hence no other case wins, uniformly even as k grows. The formula also applies to the absolute mass excess tested against any distance set after multiplying by its G-probability, since the full signed excess is a single multiple of G. This is not a claim about minima after **separately** normalizing each side to a probability law.

The neighborhood asymptotic of [Weil](https://github.com/eliottcassidy2000/math/blob/15e00597e1d1791d4ff6f0878eb634f33d12c6c9/research/weil-erdos-balanced-seam-double-accumulation-tube-law.md) counts spatial proximity to exact zeros. The present statistic instead conditions on the carry measure at the candidate seam. The depth comparison therefore holds at common relative zoom and also among seams of a fixed m at any common absolute zoom h≥m+2; it does not identify the minimizer when varying m at fixed h.
