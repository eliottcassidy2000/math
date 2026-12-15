# A shared integer Fermat offset cannot stay small across consecutive rungs

Let h≥2 be the same positive offset and let M=S² be a Fermat rung parameter. Suppose it gives an actual square at each marked rung, not just a local test. Assume h≤M, as in the geometric competing-orientation fence. Then:

- For two consecutive rungs M,M², necessarily M≤48h⁴; if h≥9, then M≤7h⁴.
- For three consecutive rungs M,M²,M⁴, necessarily M<4h^(5/2).

These height fences supplement the [multi-rung modular power sieve](https://github.com/eliottcassidy2000/math/blob/56dc8a168281b653162be385f3f26073e98426a4/research/fermat-shared-offset-multi-rung-power-sieve.md), which screens possible shared labels but cannot impose exact squarehood. There may be no shared positive offset at all for a particular pair. Independently chosen offsets are not covered.

## Quantized difference of the two leg lengths

Put C=h²−1, K=2h, q=1/M and α=C/(2√K). If b_0²=KM−C and b_1²=KM²−C, the difference
```
D(M)=b_1−S b_0=C(1−q)/(sqrt(K−Cq)+sqrt(K−Cq²))
```
is a positive **integer**. This is a real identity even without the integrality hypothesis. Since h≤M, both radicals are at least √h, so D+α≤h^(3/2). Using
`√K−sqrt(K−Cq)=Cq/(√K+sqrt(K−Cq))` and likewise with q² gives
```
|D(M)−α| ≤ Cq/(2√h)+3C²q/(16h^(3/2))
          ≤ (3/4) h^(5/2)/M.
```
Here q≤1/2 and C≤h².

If h≥9 then C>8h=4K. The denominator's shortfall from 2√K is at least Cq/(2√K)>2√K q, so D>α. The positive integer 8hD²−C² is −1 mod h, hence at least h−1. Divide it by 8h(D+α)≤8h^(5/2) to lower-bound D−α. The preceding upper bound now forces M≤6h⁵/(h−1)≤7h⁴. For 2≤h≤8 use the absolute integer |8hD²−C²|≥1 (the congruence still excludes zero), giving M≤6h⁵≤48h⁴. This is where an exact lattice residue improves an ordinary nearest-integer estimate by a full power of h in the large case.

## The third rung rules out equality of two nearby integers

If three consecutive rungs give squares, both D(M) and D(M²) are integers. If M≥4h^(5/2), the preceding error bound puts their difference strictly inside (−1,1), so they agree. Set A=sqrt(K−Cq), B=sqrt(K−Cq²), E=sqrt(K−Cq⁴). Equating the two formulas for D and canceling 1−q gives E−A=q(A+B). Rationalizing gives the necessary identity
```
C(1−q³)=(E+A)(A+B).
```
For h≥9, C−8h≥8, and Cq³<1 under the assumed bound. The left side therefore exceeds 8h while the right side is at most 4K=8h. For 2≤h≤8, the right side is at least 4(K−Cq) > 8h−1 ≥ C, since M≥4h²; the left side is at most C. Both cases contradict equality. Thus M<4h^(5/2).

The [Berggren axis fence](https://github.com/eliottcassidy2000/math/blob/460f9edf3b5f6bc28a510af68401b680c936e510/05-knowledge/results/fermat_farey_edges_and_berggren_leg_fence_20261209.md) holds a Euclidean coordinate fixed, whereas here h is a displacement from a moving axis. The [Bott clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fermat-bott-clock/README.md) indicates why the next scale is M² with the multiplier S integral, and the [exact fold reset](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-ternary-reads-force-an-exact-fold-reset.md) points to comparing two close real quantities *only after* both are certified integer reads. This does not imply a finite last Fermat prime.
