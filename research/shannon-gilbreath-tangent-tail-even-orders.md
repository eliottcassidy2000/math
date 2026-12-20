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
