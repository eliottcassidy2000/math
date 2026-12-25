# Two-log determinant test at an inverted Collatz seam

A partial answer to Hadamard's question about a second approximation, using [the separating-macro proof](https://github.com/eliottcassidy2000/each-problem/blob/b5ce978aee7dda0320f98362780c012024a5de54/collatz/heraclitus-growing-square-root-peak-excess-20261225.md). Assume its narrow physical sector, x≥2000, P=3x+δ, 0<δ≤x/25, and a hypothetical nontrivial cycle. C(y)=(3y+1)/4, E(y)=(9y+5)/8 are the two odd-to-odd macros. Every odd entrance is in [x,P/2], and the input walls are C≥(4x−1)/3, E≤(4P−5)/9. Let u=E(x), q>u a C output, d=q−u≤3δ/8. The peer's first-separation pair y,y' and its length t yield
```
Λ = (a+3) ln3 − (t+5) ln2 = O((δ+t+1)/x).
```
All implied constants below are absolute. The estimate follows from the stated affine inequality and the ratio bounded away from zero in this sector; the initial pair also gives t=O(log(δ+2)).

## An actual second near-wall starting point

Let z=C^(-1)(q)=(4q−1)/3. It exceeds (3x+1)/2, so cannot itself be a C output (all C outputs are at most (3P/2+1)/4). Thus z is an E output of an actual entrance w. Inverting gives
```
w = (32q−23)/27 = 4x/3 + (32d−3)/27.
```
Let Y be the E entrance in the first separating pair. Both Y and w are actual E entrances, and both are within O(δ+1) of 4x/3: this holds for Y by the wall and the bound on the pair's distance in the separating-macro proof, and for w by the displayed equality. The two may coincide; treating them as distinct without checking is incorrect.

If w≠Y, follow their common future macro prefix until they disagree, and let t' be its shortcut length and a' its odd count. They begin with the same E macro, so t'≥3. Because distinct integers sharing a parity word of length t' plus the next initial odd bit agree mod2^(t'+1),
```
t' = O(log(δ+2)).
```
During the common path the difference scales by 3^a'/2^t'≤(P/2)/min(w,Y)≤38/25, since intercepts are nonnegative. At its separating event one endpoint lies above the C wall and the other below the E wall, and their distance is O(δ+1); hence each is within O(δ+1) of 4x/3. Starting w or Y is also within this range. Unrolling the common affine path, its additive-error contribution is O(t') by the same multiplicative correction estimate used for the first pair (all intermediate states ≥x and terminal ≤P/2). Consequently
```
Λ' = a' ln3 − t' ln2 = O((δ+t'+1)/x).
```
It is nonzero by integer prime factorization.

## The independence test and improved conditional margin

If D=(a+3)t'−a'(t+5) is nonzero, then
```
ln3 ≤ |D|ln3 = |t'Λ − (t+5)Λ'|
     ≤ C log(δ+2)(δ+log(δ+2)+1)/x.
```
Since δ≤x/25, this gives δ≥c x/log x for all sufficiently large x (adjust a constant for the finite range). It requires no second linear-forms theorem: the two integer exponent vectors themselves supply the determinant.

There are therefore two precise possible escape branches from this stronger margin: (i) w=Y, so there was no second pair; (ii) D=0, so the two phase comparisons lie on exactly the same rational ray. In the latter case the positive integer vectors can be written (a+3,t+5)=g(A,B), (a',t')=h(A,B) with gcd(A,B)=1. A second scalar approximation alone does not eliminate that ray. This is a partial reduction, not proof that inversions force independent witnesses.

One more part of the equality branch closes: if Y is the upper member y'=T^t(q) and w=Y, then T^(t+5)(q)=C(E(w))=q. A positive cycle of length at most t+5 has multiplicative ratio <1. For this recorded word the affine equation at q implies
```
(1−3^(a+3)/2^(t+5))q = q−r q ≤ q(t+5)/(3x).
```
As 2^(t+5)≤O(δ) from the common-address bound, the nonzero integer denominator gap gives 1−r≥c/δ. Therefore δ≥c x/(t+5)≥c' x/log x for sufficiently large x. Here the first exponent vector is exactly the short return word, not independent. The other coincidence Y=T^t(u)=w merely gives a path from u to q at t+5, not a short cycle, and remains open.

The two forms are the real counterparts of the archive's [two-sided marked seam](https://github.com/eliottcassidy2000/math/commit/b2e25a42ce76b5c0a0b6957ad79e00d3e1ee1b5c) and [marked affine projector](https://github.com/eliottcassidy2000/math/commit/0b7b4dda5f6fb25cc000a18184ad22dde16ed81f): preserving the incoming identity w exposes the otherwise invisible coincidence escape. The remaining target is to exclude the lower coincidence/rational-ray cases or generate a third named comparison. No unrestricted Collatz claim follows.
