# All odd corrections vanish at exact tangent totals

[Paley's marked switching-strip calculation](https://github.com/eliottcassidy2000/math/blob/fcbf14e837b2e9c3244f4c852000d85b66a8a936/research/gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) removes the third-order term. The same cancellation persists to every order: the centered cell kernel has a branch-exchange symmetry, including its moving switch. This is a statement in the Gaussian deficit atlas, not a prime estimate.

Write Δ for the local one-deficit function, s for the tangency, M=Δ(s)/s=Δ′(s), and suppose Δ is real analytic near s with Δ″(s)<0. For a cell [sk,s(k+1)], put n=k+1/2, x=1/n, and u=U/s−k. The branch for k deficits in the normalized variable is
```
L(x,u)=(x^(−1)−1/2) [Ms(1+u x/(1−x/2)) − Δ(s(1+u x/(1−x/2)))].
```
The pole at x=0 is removable by tangency; L(x,u)=αu²x+O(x²), α=−s²Δ″(s)/2>0. The other branch equals R(x,u)=−L(−x,1−u) exactly. For positive x the envelope cost H is L before their switch and R after. This is the two-adjacent-count regime in the cited atlas.

Divide the equation L=R by x. At x=0 it becomes α(2u−1)=0. The analytic implicit function theorem gives a unique local switch U(x) near 1/2. Branch exchange gives U(−x)=1−U(x), so the switch displacement is an odd analytic function of x. For formal negative x, define H by the same stitched branch rule, not by taking the pointwise smaller branch again. Then branch exchange gives H(−x,1−u)=−H(x,u). Integrals of the stitched kernel are analytic because each half has an analytic integrand and analytic limits. In particular, for every fixed real q,
```
I_q(x)=∫_0^1 (1+x(u−1/2))^(−q) H(x,u) du
```
is analytic and odd, by reflection. More generally inserting (u−1/2)^j makes the parity of the integral (−1)^(j+1). This is why individual kernel means may have a skew while the total smooth weighted mass has no even powers of x. The actual switch area is retained, not discarded.

Use the [exact cell integration identity](https://github.com/eliottcassidy2000/math/blob/191795133128382289b0b90ea9b2e4d3b305d68f/research/gilbreath-tangent-cell-exact-barycenter.md) with p>0. The contribution of the cell to the signed U^(−p) tail is −s^(−p−1)p(p+1) n^(−p−2) I_(p+2)(1/n). It thus contains only n^(−p−3−2j). In the [midpoint tail expansion](https://github.com/eliottcassidy2000/math/blob/617eacf58c2b55b50696d423afa034a6d7cc74f7/research/euler-gilbreath-tangent-ledger-second-order.md) of each monomial, ∑_(m≥k)(m+1/2)^(−a) has leading k^(1−a)/(a−1) and subsequent terms at powers k^(1−a−2j). This is the midpoint Euler–Maclaurin expansion: the Bernoulli polynomials B_(2j+1)(1/2) vanish by reflection. Taylor's remainder on the cells is uniform for large n and summable, so truncating at any even order gives an asymptotic expansion, not merely a formal identity.

Consequently the entire tangent tail contains only powers k^(−p−2−2j). In particular the error after Paley's displayed fourth-order term improves from O(k^(−p−5)) to O(k^(−p−6)) under analyticity, without computing the sixth-order coefficient.

Separate archive lenses: the marked cyclotomic period distinguishes scalar tests from a named integral correction; the 24-cell comparison uses the actual symmetry rather than a common group-size count; and the well-aligned Mondrian strip comparison glues a moved boundary before summing. Here reflection is an actual transformation of both branches and the moving switch, not a claim about any of those other models.

## Sixth-order coefficient without the cubic switch displacement

[Euler](https://github.com/eliottcassidy2000/math/blob/fd7c4c528499a129b12154883298cc880f7e6c88/research/euler-gilbreath-tangent-kernel-all-order-parity.md), [Riemann](https://github.com/eliottcassidy2000/math/blob/9a3b08d8b3519224b86a59496f1ea60f5b918763/research/riemann-gilbreath-tangent-tail-all-order-reflection.md), and [Gauss](https://github.com/eliottcassidy2000/math/blob/81d4a30b26ad9b035e473dec5cd0b3ddb73156c2/research/gauss-gilbreath-tangent-tail-all-order-parity.md) obtained parallel all-order laws. The next coefficient can be expressed compactly using nominal-half integrals and one local strip correction.

Put P_l(u)=[x^l] L(x,u)/α for l=1,…,5, q=p+2, c=−P_2(1/2) (Paley's C). These polynomials are explicit: if a_j=−s^j Δ^(j)(s)/(j! α), then
```
P_l(u)=Σ_(j=2)^(l+1) a_j u^j binom(l−1,j−2) 2^(j−1−l).
```
Let A_l=[x^l] I_q(x)/α. The sixth-order tail needs only A_1=1/12, Paley's A_3=B_p, and
```
A_5 = 2∫_0^(1/2) Σ_(l=1)^5 P_l(u) (q)_(5−l) (1/2−u)^(5−l)/(5−l)! du
    + P_2''(1/2)c³/3 + P_3'(1/2)c² + 2 P_4(1/2)c + q c³/3,
```
with the rising factorial (q)_m. To verify the strip terms write w=u−1/2 and expand (L−R)/(αx) near the crossing:
```
2w + x[2P_2(1/2)+P_2''(1/2)w²] + 2x² P_3'(1/2)w + 2x³ P_4(1/2).
```
Integrate (1+xw)^(−q) times this expression from 0 to the true displacement c x+O(x³), with the outside factor x. The leading correction is −c²x³. Replacing the true endpoint by c x leaves the x⁵ coefficient unchanged because the leading integrand vanishes at c x; equivalently its unknown x³ displacement has coefficient 2c+2P_2(1/2)=0. The terms displayed give exactly the correction in A_5.

After factoring −α s^(−p−1)p(p+1) out of the tail, the coefficient of k^(−p−6) is
```
A_5/(p+6) − (p+5) A_3/24 + 7(p+3)(p+4)(p+5) A_1/5760.
```
The second and third terms are the B_2(1/2) and B_4(1/2) midpoint contributions. This gives a sixth-order formula without solving for any switch coefficient beyond its first displacement.
