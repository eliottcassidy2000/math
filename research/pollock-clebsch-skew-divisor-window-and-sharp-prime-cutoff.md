# The Clebsch zero-skew chart stops at prime 421, and bounded skew is sparse

For five shifted positive indices x_i≥1 (x_i=1 allows a zero summand), write
```
S=Σx_i, Q=Σx_i², N=Σ(x_i³−x_i)/6,
K=25Σx_i³−15S Q+2S³ = (1/5)Σ(5x_i−S)³.
```
The vanishing K=0 is the entire centered Clebsch geometry, including nonlinear rational directions, not only its fifteen Petersen lines. The exact last prime target on this whole geometry is **421**. More generally a finite register of allowed K values misses density one of integer targets, even if one allows all geometric directions and all centered heights. These are obstructions to restricted proof strategies, not to the unrestricted conjecture.

## A divisor window for every small-skew chart

Direct substitution gives
```
150N−K = S(15Q−2S²−25).
```
On N∈[X,2X] with x_i≥1, positivity and convexity bound S both ways: S³/25≤Σx_i³=6N+S≤S³. Thus S is between two absolute positive multiples of X^(1/3). For a fixed K∈[−X,X], the positive integer 150N−K is O(X) and has a divisor in that same fixed-ratio window. Cover the window by a constant number of (y,2y] intervals, y comparable to X^(1/3). [Ford's divisor-interval theorem](https://arxiv.org/abs/math/0607473) bounds the number of eligible integers, hence eligible N by injectivity, by
```
O(X / ((log X)^δ (log log X)^(3/2))),
δ = 1−(1+log log 2)/log 2.
```
The implied constant is independent of the selected K in that range; a growing allowed register of L(X) values multiplies the bound by L(X). In particular if B(X)=o((log X)^δ (log log X)^(3/2)), the N in [X,2X] that admit even one representation with |K|≤B(X) are o(X). This is a density result about actual positive-index values, not about congruence admissibility.

## Exact prime range when K=0

Modulo 5, vanishing forces S≡0 mod 5. Put m=S/5 and w_i=x_i−m, so Σw_i=Σw_i³=0 and Q₀=Σw_i². Expanding gives
```
6N = m(5(m²−1)+3Q₀).
```
For a prime N, convexity gives N≥5F(m); when m≥2 this exceeds m, so m|6. The sharp real bound in the positive simplex is Q₀≤4(m−1)². If m=1 there is nothing to prove. Otherwise normalize |w_i| by m−1. Each negative magnitude is at most 1. If there are at most two negatives then their mass s is at most 2. If there are at least three negatives then there are at most two positives, so their cubic sum is at least s³/4, but equals the negative cubic sum, which is at most s. Again s≤2. The negative squared sum is at most s and Cauchy bounds the positive squared sum by sqrt(s·s)=s. Equality occurs at deviations (m−1,m−1,−m+1,−m+1,0). This gives the coarse prime bound 475. The exact finite check for m=1,…,6 gives:
```
m=1,4,5: none
m=2: 5,7
m=3: 23
m=6: 181,199,223,229,271,277,283,331,349,367,379,421
```
The witness for 421 is (1,2,6,10,11). To replay, enumerate five nondecreasing positive integers with sum 5m, choosing each next x between the previous x and floor(remaining sum / remaining slots), retain Σ(x−m)³=0, and test N for primality. This accounts for every permutation orbit. Therefore every prime beyond 421 that admits a Pollock representation necessarily requires nonzero centered skew, not simply a different point or line in the Clebsch chart.

Geometry link: [Petersen–Clebsch paired atlas and the two-rail modular bound](https://github.com/eliottcassidy2000/math/blob/7276ee092d9a83fc99f497d21a6d77f7f35dc5f3/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md). The modular lift handles low and high residue bits; the divisor window explains why trying to neutralize the centered cubic term at the integer stage has a genuine cost.
