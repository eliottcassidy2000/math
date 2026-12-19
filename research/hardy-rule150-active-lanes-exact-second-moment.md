# Active Rule 150 lanes: the exact second moment has a third growth root

Complement [the Fibonacci first moment](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) and [Weil's minimum-lane cubic](https://github.com/eliottcassidy2000/math/blob/fd0c936e00bb2b8880f7c97f663c0da3d269b42d/research/weil-rule150-minimum-active-lanes-dyadic-block.md). In the public singleton let M(n) be the active-lane count at distance n. If n is uniform in [2^(h−1),2^h), then E M(n)^2 grows like a positive constant times (ρ/2)^h, where ρ=5.35026174113... is the largest root of
```
ρ³−6ρ²−4ρ+40=0.
```
In particular the squared coefficient of variation plus one grows exponentially at per-octave factor ρ/(2φ²)=1.0218090682..., where φ is the golden ratio. The spread is not constant after rescaling by the mean.

## Exact recurrence, including the right endpoint correction

Use Weil's triples (a,b,d)=(M(n),M(n+1),wt(J_n+J_(n+1))), with children (2a,d,a+b) and (d,2b,a+b). Sum four polynomials over one dyadic block:
```
A=Σ(a²+b²),  B=Σab,  C=Σd²,  D=Σ(a+b)d.
```
The two children give the closed transfer
```
A′=4A+2C
B′=2D
C′=2A+4B
D′=2A+4B+2D.
```
The depth-one vector is (5,2,1,3). If S_h denotes Σ_(2^(h−1)≤n<2^h) M(n)² then
```
S_h = (A_h−3·4^(h−1))/2.
```
Indeed A_h counts each internal square twice and each endpoint once, and the endpoint counts are M(2^j)=2^j. First values: 1,5,38,220,1320,7472,42080,232640,1277568,6961920. Independent iteration of the lane triples through depth 17 agrees with the same transfer (see replay below).

The characteristic polynomial of the transfer is x(x³−6x²−4x+40). The matrix is nonnegative and primitive: its directed support is strongly connected with a self-loop. Perron–Frobenius gives positive leading growth ρ^h in A_h; the 4^h endpoint correction is lower order. Divide by the block length 2^(h−1). The first moment on these blocks grows at rate φ^h by differencing the linked exact cumulative sum, so the variance assertion follows since ρ>2φ².

Replay: start with the sole triple (1,2,1). At each depth sum a² directly over the array of triples; replace each triple by its two children, in their displayed order. Separately iterate the four-counter transfer and subtract the endpoint correction at each step. This is a forward statistic of an additive public control, not a result about Rule 30's singleton center or prime-gap cooling.
