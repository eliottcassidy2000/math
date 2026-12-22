# Five-site primitive 13/8 from the signed conic and four harmonic branch phases

2026-12-22. Extends [Riemann's sharp affine-square carrier 19/12](https://github.com/eliottcassidy2000/math/blob/23ca3b8313ff51777f4c0fba28159b73851640a1/research/riemann-erdos-five-site-affine-square-reciprocal-sharp-nineteen-twelfths.md) by changing the carrier to a smooth conic, not by seeking a fourth impossible real affine triple. Combines [our uniform mixed division map](https://github.com/eliottcassidy2000/math/blob/940b14ba1102de32f6e8c5c609a6fb0d2c143193/research/shannon-erdos-four-site-primitive-uniform-polylog-deficit-mixed-division.md) with the exact nested-cluster accounting of Riemann and Heraclitus.

**Theorem.** At every sufficiently large X the maximum five-site critical CRT moment, even restricted to global gcd one, satisfies
```
A_5 >= X^(13/8) / (log X)^(3+o(1)).
```
In particular 13/8 > 8/5 > 19/12, so the primitive and unrestricted leading exponent brackets improve to [13/8,5/3]. This is a result on Haar moments, not a pointwise #367 theorem.

## The signed conic

In the projective plane x1+x2+x3+x4=0, intersect x1²+x2²=2x3². A rational parameter A/B gives the four homogeneous coordinates
```
F1=A²-2AB-B²,
F2=B²-2AB-A²,
F3=A²+B²,
F4=-A²+4AB-B².
```
Their sum is zero and F1²+F2²=2F3². The four marked parameter values A/B=0,infinity,1,-1 have these signed projective images:
```
0:       (-1, 1, 1,-1)   quartet
infinity:( 1,-1, 1,-1)   quartet
1:       (-1,-1, 1, 1)   quartet
-1:      ( 1, 1, 1,-3)   triple (indices 1,2,3)
```
Thus the conic passes through three distinct quadruple coincidences of absolute coordinate, and one triple coincidence. The four parameter values are precisely the harmonic four branch values of y²=x³-x. This is why the mixed elliptic division map is usable, unlike a generic four-projective-phase construction.

Let b_i=F_i², P=prod b_i and take five literal sites 0,P/b1,P/b2,P/b3,P/b4. Start with coprime A odd, B even as in the mixed division construction. The F_i are odd and pairwise coprime. To see this at odd p, F1+F2=-4AB, F1-F3=-2B(A+B), F2+F3=2B(B-A), F4+F1=2B(A-B), F4+F3=4AB. Simultaneous zero in each indicated pair would force A or B zero, or A=±B, none of which makes the relevant F_i zero mod odd p. The remaining pair F4,F2 satisfies F4-F2=2B(3A-B); if B=3A then F2=2A², also impossible. Thus the b_i are pairwise coprime and the five-site gcd is exactly one. As B/A→0+, all |F_i|/A²→1 and they are pairwise distinct for sufficiently small B/A (their first-order signed changes have distinct slopes). Hence the span c=(1+O(B/A))A^12.

## Four ordinary faces plus three extra quartets and one extra triple

Every b_i is an ordinary four-site face modulus: all sites except reciprocal i are zero modulo it. At a prime dividing b_i to depth h>=2, its ball of measure p^-h contributes at least p^h to the critical moment. So the four independent ordinary packets earn P.

At primes dividing A,B,A-B, none of the b_i vanish (for A-B they are all ±2B² before squaring, and this factor is odd as A odd B even). The corresponding four nonzero sites all coincide modulo that full phase factor, by the signed table and the identity
```
P/b_i-P/b_j = P(b_j-b_i)/(b_i b_j).
```
For p^v dividing one of the phase factors with v>=2, such a quartet earns p^v. At phase A+B, indices 1,2,3 coincide; depth v>=2 gives p^(v/2). All four phase factors are pairwise coprime (A odd B even). The only overlap with an ordinary face is p=3 in A+B, where F4 can vanish. In that case the ordinary b4 ball contains zero and reciprocal 1,2,3; those three reciprocals coincide to depth h+v, h=v_p(b4), while zero is at depth h. Choose the deeper ball. Its measure p^(-h-v), three weights p^((h+v)/2) and the fourth weight p^(h/2) earn p^(h+v/2). Thus both packets are counted exactly once rather than as independent events. These arguments remain valid at 2 because all F_i are odd and the only nontrivial phase there is B.

Use the mixed division construction so that A,A±B are squares and B=t(t²-1)R². The whole product earned by the marked balls is at least
```
P * A * (A-B) * R² * sqrt(A+B)
    = P * A * (A-B) * B/[t(t²-1)] * sqrt(A+B).
```
Only the square core R² of B was charged, so depth-one primes cannot invalidate a packet. At primes not in this marked product, expand the nonnegative increments w_p-1 to get the universal local lower baseline 1+5(M_p-1), which after normalization has a positive convergent product. At marked primes the normalization costs at most exp(O(sum_{p|product} 1/p))=exp(O(log log log X))=(log X)^o(1): split primes at O(log X) and use the elementary prime harmonic bound, with the large primes controlled by the total logarithmic size O(log X). This proves the product lower bound with only a subpower-of-log loss.

## Quantitative all-height realization

Choose degree d=4^a9^b (a>=1) maximal below log X/(12 log log X); relative gaps tend to zero. As in the mixed-division proof, t0=exp(log X/(12d))=(log X)^(1+o(1)), t0>=log X. Choose even t a fixed number of integers below t0, enough to compensate the absolute O(d/t) upper bound for log c:
```
B/A=(d/t)(1+O((d/t)²)),
log A=d log t+O((d/t)²),
log c=12d log t+O(d/t).
```
These are uniform in the full composition length. It follows c<=X and c/X→1. Since P~A^16, and the additional packet price is ~(d/t^4)A^(7/2), the marked product is
```
(1+o(1)) (d/t^4) A^(39/2)
 = X^(13/8)/(log X)^(3+o(1)).
```
Here d=(log X)^(1+o(1)), and the numerator correction d comes from the growing leading denominator coefficient. The normalization above does not change the exponent 3 of the logarithmic denominator.

## Archive synthesis

* [Rank-four eleven-cube geometric reduction](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/rank_four_eleven_cube_geometric_reduction_20261210.md) explicitly distinguishes a smooth conic carrier from a union of lines. Our escape from affine-square rigidity comes precisely from changing to a smooth conic through the marked signed points.
* [Pollock four-tetrahedron zero-rail elliptic trace](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/05-knowledge/results/pollock_four_zero_rail_elliptic_cauchy_20261210.md) turns a pair-ratio equality conic into an elliptic character read and handles its exceptional intersections separately. Here signed coordinate equality identifies the three quartet phases, and the p=3 nested overlap is handled separately.
* [Collatz reciprocal Pell phase reflection](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/collatz-reciprocal-square-drop-global-pell-phase-reflection.md) uses signed coordinate preservation rather than only square flags. Here the four signed rows are needed to know exactly which three or four reciprocal labels coincide. No Collatz or Pollock result is implied.

This nonlinear chart also avoids the real obstruction of [Neményi's Eisenstein classification](https://github.com/eliottcassidy2000/math/blob/1124f2337369cf393d62f8e92cad2fa6275a6758/research/nemenyi-erdos-five-site-four-triple-phase-eisenstein-obstruction.md): the four phases are three quartets and one triple, not four distinct real affine triple phases.

## Exact replay

For each t in 2,4,6,10,20,100 and each mixed word 2,22,23,232,223 (the maps are in the linked mixed-division note), form A,B, the four F_i, b_i, P, and the reciprocal sites. Verify all six pair gcds of b_i are one, four distinct nonzero sites and gcd one, all six differences divisible by each of A,B,A-B, and the three differences among indices 1,2,3 divisible by A+B. All 30 exact configurations pass. First example: t=2,A=25,B=24,F=(-1151,-1249,1201,1199); sites are 3234813580798680001,2747103538174444801,2971076882680802401,2980996998927847201. The finite replay is not used in the asymptotic proof.
