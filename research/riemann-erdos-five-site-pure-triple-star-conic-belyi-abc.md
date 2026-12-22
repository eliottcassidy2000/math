# The pure-triple star is realizable: a degree-16 Belyi barrier for its arithmetic activation

2026-12-22. Resolves one of the two formal signed patterns left in [our quadratic saturation reduction](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/research/riemann-erdos-five-site-quadratic-saturation-sign-graph-obstruction.md). **Proved**: the star can saturate all 24 polynomial pair degrees, over Q. But for the explicit star carrier below, ordinary abc implies a 13/8 moment ceiling even allowing arbitrary scalar activation. This is not an unconditional 5/3 lower bound or a global upper bound.

## 1. A signed conic through all eight triple phases

The star means one triple (say 123) has two occurrences with identical signed patterns; its three pairs repeat, and the other three triples have one repeated pair each. A natural realization is
```
F1=P-Q, F2=P, F3=P+Q, F4=Z;
P=2uv, Q=u²+3v², Z=u²-3v².
Z²+3P²=Q².
```
In the affine conic coordinates t=P/Q, z=Z/Q, we have:

* Q=0: two distinct complex projective phases. F1=F2=F3, while F4 differs in square. This is the repeated three-edge center.
* t=1/2: z=±1/2; triple 124.
* t=-1/2: z=±1/2; triple 234.
* t=0: z=±1; triple 134.

The two phases of each outer triple have the same relative sign on its pair from {1,2,3}, and opposite relative signs on the edges to 4. They exhaust all pair roots of b_i=F_i² (each pair has four simple degree units). There is no quartet phase. Thus this is an exact algebraic saturation of the pair-charge ratio 1/6; the star is not merely a combinatorial candidate. The pure-triple matching case remains open in this note.

At the real rational parametrization the four degree-two phase factors are
```
Q=u²+3v², uv, (u-v)(u-3v), (u+v)(u+3v).
```
The first is irreducible over the reals; the other six linear roots are rational. At uv=0 the triple 134 is nested in the ordinary b2 face, since F2=2uv. Away from p=2,3 the other ordinary b_i and phase factors have pairwise disjoint prime support, except exactly these two nested roots; all claims follow from substituting the indicated phase and the fixed resultants.

## 2. The exact activation ledger

Take primitive integers u,v, T=max(|u|,|v|), with all named forms and linear phase factors comparable in absolute size to their degrees in T. Restrict bounded valuations at 2,3. Set b_i=F_i², P0=product b_i, sites 0,P0/b_i, and let an arbitrary scalar g multiply them. The physical span X=Theta(gT^12).

All four b_i are already powerful and contribute P0 of degree 16. The uv phase is nested in the b2 quartet, so its entire extra triple depth earns sqrt(|uv|), degree 1, even at exponent-one primes. The other three phase factors have total degree 6; they are unprotected triple phases. Let S be their exponent-one prime product, excluding 2,3, and s_i the log mass of S at scalar depth i=0,1,>=2 respectively. Then
```
log A_5 <= (3/2)log g +20 log T -(1/2)s0-s1+o(log X)
log g >= s1+2s2,       log X=12log T+log g+O(1).
```
Indeed an unprotected triple of depth one earns zero without activation. At common scalar depth one it earns only p (three weights at depth two and the other two suppressed), versus the untruncated ideal p^2; at common depth >=2 the ideal reward is realized. This prices missing packets once. The ideal profile degree 20 is 16 plus half of the eight triple degrees. The local valuation shell bounds and fixed-resultant corrections from the previous notes justify the subpower error. With g=S² all packets are activated and the corresponding leading equation is log A_5=20log T+3log S+o(log T).

## 3. An explicit degree-16 three-term abc certificate for the eight phase roots

The total phase product is
```
F=Q uv (u²-v²)(u²-9v²), of degree 8.
```
Rather than appeal to a general binary-form radical theorem, use the degree-four rational map z0=12u²v²/Q² and compose with H(z0)=(256/27)z0³(1-z0). The critical values of z0 are 0,1,infinity, and H merges its marked value 3/4 into 1 while keeping critical values among 0,1,infinity. More importantly the exact arithmetic identity (R=u²v²)
```
U=2^14 u^6 v^6 Z²,
V=Q^8,
V-U=(Q²-16R)² (Q^4+32 R Q²+768R²),
Q²-16R=(u²-v²)(u²-9v²).
```
follows from 27(1-H(z))=(4z-3)²(16z²+8z+3). All three entries are nonzero in the stated nondegenerate regime (exclude Z=0 or roots of the displayed phase factors; these do not occur for nonzero generic primitive integer inputs).

Their common gcd is bounded after the fixed 2,3-depth restriction, since primitive u,v make Q coprime to uv Z outside 2,3. The height is Theta(T^16). The radical is bounded by C rad(F) T^10: beyond the eight marked phase factors, only Z of degree two and the last homogeneous degree-eight factor occur. Ordinary abc consequently gives rad(F)>=T^(6-o(1)). On the other hand the simple-prime product of F is at most C|uv|S<=CT²S. Thus rad(F)²<=|F| CT² S=O(T^10 S), which implies log S>=2log T-o(log T).

Now subtract (3/2)log X from the leading upper budget in §2:
```
log A_5-(3/2)log X <= 2log T-(1/2)s0-s1+o(log X).
(1/8)log X >= (3/2)log T+(s1+2s2)/8+O(1)
            >= 2log T - s0/4 - s1/8 - o(log X).
```
Hence log A_5 <= (13/8)log X+o(log X), under ordinary abc. This caps the explicitly exhibited star even with arbitrary scalar depth choices. It does not cap other nonlinear stars, the remaining matching, or unrelated five-site carriers. In particular it does not prove abc, 13/8 as a global ceiling, or a pointwise Erdős statement.

## Verification
1,071 exact primitive input pairs u<v<=60 (u<=50), excluding degenerate phase factors, verified the degree-16 identity and pairwise coprimality of all four F_i away from 2,3. The algebraic phase coverage follows from the conic equations, not numerical testing.

## Fresh archival routes
* [THM3576 higher-exponent Belyi Keller collision tower](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3576-higher-exponent-belyi-keller-collision-tower.md) supplies explicit critical-value composition; here the degree-16 radical invoice is elementary rather than a monodromy claim.
* [October ternary ports and golden defect](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ternary_ports_golden_defect_20261018j.md) distinguishes a labeled star-triangle boundary from scalar connectivity. Our central triple is the literal star coordinate.
* [Rank-four folded Smith Eisenstein aliases](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_folded_smith_fourth_moment_eisenstein_aliases_20261215.md) motivates using the actual signed norm-conic to distinguish repeated and flipped pair events.

This complements Hadamard's arbitrary-activation abc barrier for translated blocks and Hardy's genus obstruction in the Eisenstein norm carrier. Pure-triple geometric saturation need not imply a cheap arithmetic height family.
