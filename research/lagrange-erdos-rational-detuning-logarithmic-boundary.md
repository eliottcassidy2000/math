# A sharp logarithmic finite-size term on every fixed rational detuning

[Shannon's fixed-detuning law](https://github.com/eliottcassidy2000/math/blob/ba173053dfbb2c5dee36f8a84e7635d84c72284c/research/shannon-erdos-page-spread-all-rational-resonances.md) gives the limiting spread-three fraction on a resonant rectangular omission host, and [Erdős's near-square bound](https://github.com/eliottcassidy2000/math/blob/c725c8ea86b31289d867867aab859cadf83e259b/research/erdos-rectangular-page-spread-fixed-gap-closed-density.md) shows an O(log n/n) contribution from the extreme quota rows at fixed gap. The logarithmic coefficient is **independent of detuning** at each rational aspect.

Fix coprime p,q>0 and a fixed integer d. Let b,c grow with qb−pc=d, put n=min(b,c), and let D(p,q,d) denote the spread-three limit. Then the finite proportion is
```
D(p,q,d) − ((1/b + 1/c)/3) (1−1/(p+q)^2) log n + O_(p,q,d)(1/n).
```
For p=q=1 this gives exactly the square logarithmic coefficient, also on every fixed nonzero shore gap. At aspect 2:1 it gives −(4/9)(log c)/c to first order, both on the 5/12 ray and the 7/12 detuning line. This is the shared omission host, not the unrestricted Erdős problems.

## From exact integer quotas to a thin continuous strip

Use [Hardy's exact classifier](https://github.com/eliottcassidy2000/math/blob/a25f03e3c7c311c0b03cf9a4b06ec03ed76b30ec/research/hardy-erdos-rectangular-omission-six-inequality-spread-classifier.md). With t=a/(bc), x={a/b}, y={a/c}, let
```
e=x(1−x)/c + y(1−y)/b.
```
The first width-two band differs by O(1/n) of all samples from the discrete count of
```
 t<min(x,y),    x+y−1+e/t ≥0.
```
The exceptional nonmixed margins already cost O(1/n). The two rounded quota comparisons replace t<x and t<y by thresholds within O(1/n); along each row a=bj+r they have absolute x-slopes bounded below away from the finitely many wraps. The second band uses the simultaneous reflection of the displayed thick region (with 1−t in the denominator); its quotas have the same estimate. Any overlap is confined to O(1/n) quota strips because it would require t within O(1/n) of both x and y.

For the first band, the empirical count and the Haar phase surface count of this *n-dependent thick region* differ by O_(p,q,d)(1/n), not O(log n/n). To see this, write the surface as the q branches
```
 y={(p x+d t+k)/q},   k=0,…,q−1,
```
with x,t uniform, where braces indicate fractional part. For a=bj+r, x=r/b, t=(j+x)/c, and k≡pj mod q. A block of q consecutive j rows therefore samples each branch once. Fix a sufficiently large constant K and discard t<K/n at cost O(1/n), including whole straddling blocks. Within each remaining block freeze t at its lower endpoint τ. Across the block this changes t by O(1/n). The wrap and the first two quota thresholds move through x-measure O(1/n); the last threshold has t-Lipschitz bound O(1+1/(n τ²)), so its change is O(1/n+1/(n²τ²)). On each unwrapped branch its x derivative is 1+p/q+O(1/(nτ)), bounded below for τ≥K/n. Thus the x-length changing the final predicate under freezing is O(1/n+1/(n²τ²)). The frozen test is a union of boundedly many intervals, with O(1/b) rounding error. The same comparison applies to continuous t throughout the block. Summing gives O(1/n): for block indices j, the additional error is the row weight O(1/n) times a summable O(j⁻²). The reflected band is handled at 1−t in exactly the same manner.

## The log comes from the low-row end

On the phase surface, for t bounded below by a small constant ε>0, thickening x+y>1 by e/t has mass O(1/n). For K/n≤t≤ε, the interior intersections with x+y=1 approach
```
x = j/(p+q), y=1−x,    j=1,…,p+q−1 .
```
Each intersected branch has x slope (p+q)/q for x+y−1 and branch weight 1/q. Put H=1/b+1/c. At an interior crossing x_j(t) the width of the added strip, in branch-weighted measure, is e(x_j(t),1−x_j(t))/[(p+q)t]+O(1/(n²t²)). This follows by solving the cutoff at its old crossing and using the O(1/(nt)) Lipschitz bound for e/t. Since x_j(t)=j/(p+q)+O(t), e there equals H[j/(p+q)] [1−j/(p+q)] + O(t/n). Extra crossings near (0,1) and (1,0) contribute O(1/n): the old crossing is O(t) from a corner, e vanishes at that corner and has Lipschitz constant O(1/n), and the perturbed x derivative stays bounded below. This bound also applies if a crossing lies just outside its unwrapped branch. Deleting the part failing t<min(x,y) cannot increase those corner contributions and does not affect the interior strips for small enough ε. Therefore the added measure per t is
```
(H/t) [(p+q)^2−1]/[6(p+q)^2] + O(1/n + 1/(n²t²)).
```
The first term integrates to H log n times its stated factor; the errors integrate to O(1/n). The upper-row end contributes the identical amount by reflection. Both increase width-two feasibility, so they decrease spread-three density, proving the formula.

## A short form of the leading constant

Independently of Shannon's tetrahedron evaluation, integrate the Fourier characters of qy−px−dt over the first open band. At a given t, this is the square [t,1]^2, minus the triangle x,y≥t, x+y≤1 when t<1/2. Put A=2π i l for a nonzero Fourier mode l. The square integral before multiplying by exp(−Adt) is
```
−[1−exp(−Apt)−exp(Aqt)+exp(A(q−p)t)]/(A²pq).
```
The triangle integral is
```
 ( exp(A(p+q)t)/(p(p+q))
 + exp(−A(p+q)t)/(q(p+q))
 − exp(A(q−p)t)/(pq) ) / A².
```
Both O(l⁻²) bounds are uniform in t, so their conditional phase expansions may be integrated term by term. The sum of the nonzero modes exp(A k t)/A² is −B₂({kt})/2, whose integral vanishes on both [0,1] and [0,1/2] for every nonzero integer k. For k=0 those integrals are −1/12 and −1/24. The zero mode gives the independent-cube mass 1/4 for the first band. It follows, adding coincident indicators when necessary, that
```
D(p,q,d)=1/2 − [d=0]/(6pq)
 + ([d=−p]+[d=q])/(6pq) − [d=q−p]/(12pq)
 − [d=p+q]/(12p(p+q)) − [d=−p−q]/(12q(p+q)).
```
This gives 1/4,2/3,11/24,1/2 on fixed square detunings |d|=0,1,2,≥3. The log term above is the same across these different limits. Exact classifier checks at shores of smaller size 700 on seven rays and detunings gave bounded first-order residuals after subtracting the log. Separately the Fibonacci host 377×610 has 111,674 spread-three instances out of 229,970 (48.56025%); this finite comparison uses the classifier, not a fixed-detuning claim about the Fibonacci sequence.
