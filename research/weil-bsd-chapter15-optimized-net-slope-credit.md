# Optimizing the net slope credit in the actual BSD auxiliary-form step

This follows the [pinned rank manuscript](https://github.com/openai/math/blob/da599f2cecbc41da346df8a6f7af76ef37f27771/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex), Lemmas 15.7–15.9 and inequalities (15.8), (15.11), (15.12). It combines [Shannon's simplex index](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md), [Euler's weighted intercepts](https://github.com/eliottcassidy2000/math/blob/072d956c0dfd803b8c34291515c4725b87fc2cae/research/euler-bsd-anisotropic-simplex-cut-optimal-height.md), and [Riemann's shorter blocks](https://github.com/eliottcassidy2000/math/blob/b4a4ef481f385ae71d0db38716f5e44f5c342b88/research/riemann-bsd-shorten-block-prime-credit.md). The local lattice and optimization below are exact within the stated asymptotic model. The net slope interpretation keeps the manuscript's comparison and transfer assertions as premises, not as independently verified theorems.

Write τ=0.98 for the local kernel fraction, ρK for the precision, and yK=0.05 nK for the required prime-field power. Keep n,ρ,y fixed. In the one-pencil step let h be the auxiliary degree, and choose the weighted simplex intercepts
```
U_q=ceil(u h/q),  V_q=ceil(v h/q),   u>0, 0<v<1 .
```
All sufficiently large primes allow h≥(q+1)V_q if h is chosen sufficiently large after the finite prime set. There is no need to use a common integer b to prescribe the intercepts.

## Two competing rates

The index at q has log at most
```
(q+1) [U_q V_q+U_q+V_q−gcd(U_q,V_q)] log(q)/2.
```
This is the direct sum of the exact marked pages. CRT and pigeonholing in h+1 coefficients divide the summed log index by h+1, up to a bounded rounding term. The shortening uses the K/(2h)-th power, so another division by 2h gives the contribution at infinity. With the finite primes fixed and h→∞ this is at most
```
(uv/4) Σ (1+1/q) log(q)/q
```
plus the uniform pencil-norm constant. The difference from (uv/4)Σ log(q)/q is bounded independently of the prime set by convergence of Σ log(q)/q².

In an M_q-step block the total number of simplex factors, on the manuscript's integral stages, is M_q K/(2h). A surviving term with q-exponent below ceil(ρK) has integer exponent A<ρK. A term with prime-field exponent below yK has B<yK. Such a term cannot reach the weighted cut if
```
M_q >= 2q(ρ/u + y/v).
```
This follows directly from A/U_q+B/V_q < (Kq/h)(ρ/u+y/v). With M_q the ceiling of the displayed bound, the manuscript's block argument gives leading per-step credit τρ/[2(ρ/u+y/v)] times Σ log(q)/q. The block rounding changes the sum by a bounded term, since 1/ceil(cq)=1/(cq)+O(q⁻²) with c fixed. Terminal blocks are discarded as in the manuscript. The order of limits stays the same: fix the finite prime set, choose h, and only then increase the third width and use the large integral stages.

## Exact optimum within this linear certificate

The leading **net** coefficient multiplying Σ log(q)/q is therefore
```
G(u,v) = τρ/[2(ρ/u+y/v)] − uv/4.
```
At fixed uv, AM–GM minimizes the denominator at ρ/u=y/v. Thus write u=2ρt and v=2yt. The net coefficient becomes the strictly concave quadratic
```
G = τρ t/2 − ρ y t².
```
Its unconstrained maximum occurs at t=τ/(4y), giving
```
u=τρ/(2y), v=τ/2,  maximum G=τ²ρ/(16y).
```
The optimal v=0.49 satisfies the actual degree cap with slack for all sufficiently large q. In the manuscript's numbers the maximum is **1.2005 ρ/n**, and the block length is ceil(8y q/τ)=ceil((20/49)n q). The auxiliary height pays exactly half the leading local credit at this optimum. This balances the gains simultaneously; taking the shortest block at fixed intercepts or minimizing the index at fixed block length alone does not optimize their difference.

With the transfer assertions unchanged, the same slope contradiction can use this positive coefficient: an arbitrarily small fixed loss from choosing finite h can be left in the coefficient, and the convergent reciprocal-square errors are bounded. This doesn't change the rank statement, prove a new kernel transfer, or bound the least finite prime set without controlling the remaining constants. In particular, it does not optimize over all possible ideals or powers with cancellation.

The relevant archive distinctions are the marked Newton-page degrees, shared CRT source, and positive-window guard budget: here the marked pages give the actual index, the shared form is chosen before the third width, and the net reserve has to remain positive after subtracting the cost at infinity. The calculation is about the actual Chapter 15 parameter budget rather than the finite tournament sign budget.
