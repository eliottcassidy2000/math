# The exact generic cost of keeping the ordered Fermat Frobenius legs

This continues the [stable cotangent and tame different calculation](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md), [wild Laurent chart](absolute_fermat_wild_chart_and_different_20261210.md), and [marked graph test](shannon_absolute_fermat_transverse_jet_and_frobenius_obstruction_20261212.md). The local cotangent and discriminant inputs remain unchanged. The new proof measures what an actual global curve must pay if it is required to carry the locally marked Frobenius graphs and their intermediate points. It does not construct an absolute shtuka or give the effective adelic slope.

## 1. Ordered compositions are independent Kummer extensions

Fix p≥5, K=Q_p(ζ_p), λ=ζ_p−1, and the Fermat curve v^p=t^p−1. The normalized parameter is u=t/λ. Take powers of p
```
N_0=1 < N_1 < ... < N_k.
```
To carry the ordered history, require a Fermat point at each scale u_i=u_0^(N_i). In the generic fiber put t=t_0 and obtain the simultaneous equations
```
t_i = λ^(1−N_i) t^(N_i),      v_i^p = f_i(t) = λ^(p(1−N_i)) t^(p N_i) − 1.
```
Let D be the smooth projective normalization over K of this function field. The pN_i roots of f_i are simple. Every root has valuation (1−1/N_i)v_p(λ), strictly increasing with i. Therefore the finite branch sets are geometrically disjoint. At each, exactly one f_i has order one while all other f_j have order zero. This detects every coordinate independently in the group of rational functions modulo pth powers, even over an algebraic closure. Thus D is geometrically connected and [K(D):K(t)]=p^(k+1), with group (Z/p)^(k+1). The projection to the first Fermat curve has degree p^k, with no degree savings from ordered composition.

On the normalized special disk, the previous Artin–Schreier parameter satisfies u=w^p−w. The ordered comparison therefore has the p^k disjoint graph legs
```
w_i = w_0^(N_i) + j_i,     j_i∈F_p,  1≤i≤k.
```
The choice through the ordered origins is all j_i=0. The generic irreducibility above says no union smaller than the whole can be selected as a union of generic components. Marking the special leg is still meaningful locally.

## 2. Genus and the sharp lower bound for algebraic selectors

At the p Σ_i N_i finite branch points the inertia order is p; infinity is unramified because each f_i has degree divisible by p and geometric residue units there have pth roots. Riemann–Hurwitz gives the exact formula
```
2g(D)−2 = p^(k+1) [ (p−1) Σ_(i=0)^k N_i − 2 ].
```
Suppose a connected smooth projective curve E over an algebraic extension of K carries nonconstant first-point projection and all the algebraic coordinate equations of this ordered history. Its function field must contain the Kummer field of D after that base change. Hence E maps nontrivially to D and g(E)≥g(D), with D attaining the bound. Extending constants alone does not reduce the degree or genus. This is a sharp obstruction to representing all generic stages by an auxiliary curve of bounded degree or genus.

Even the single endpoint graph N=p^m has genus
```
1 + p²[(p−1)(N+1)−2]/2.
```
Keeping *each* intermediate step N_i=p^i through m instead uses degree p^(m+1) over the base projective line and genus
```
1 + p^(m+1)[p^(m+1)−3]/2.
```
Their distinction is storing the ordered coordinates, not changing the final parameter. For p=5 and m=2 the endpoint has genus 1,276; the full three-point history has genus 7,626. The first two-point graph at p=5 has genus 276.

## 3. Exact holomorphic sectors, not just a genus

For 0≤a_i<p use the deck character (ζ_i)↦∏ ζ_i^(−a_i). Every rational differential with that character is
```
h(t) dt / ∏ v_i^(a_i),   h∈K(t).
```
At a branch point of f_i the different of t has order p−1, the denominator has order a_i, and a pole of h would cost at least p. Thus h cannot have a pole there. Away from those branch points it cannot have a finite pole either. At infinity the v_i have pole orders N_i, t has pole order one, and dt has pole order two. So holomorphic sections are precisely the polynomial h of degree at most Σ_i a_i N_i−2. The exact character dimension is
```
max(0, Σ_i a_i N_i − 1).
```
Summing over the characters recovers the genus. In particular fixed nonzero last-stage weights carry a sector of size proportional to the final power N_k. Forgetting a whole stage preserves only the invariants under that coordinate's deck group; it discards precisely the nonzero stage characters. Thus even a successful transfer of total degree would not retain the full ordered local observable.

## 4. What this does, and does not, settle

The previous full-depth test separates finite-place determinant size from actual archimedean nonvanishing. This checkpoint is independent: even before imposing a section norm, literal algebraic selectors of the marked wild history require the degree and genus above. The local cotangent norm, tame radical contribution, and wild different bound still match their earlier formulas. A viable support-truncated alternative must avoid replacing ordered formal comparison legs by these characteristic-zero history curves at every depth, or explicitly compensate their complexity. This is not a no-go theorem for nonalgebraic marked comparisons, a different global category, or an Arakelov slope estimate. No claimed consequence for abc, Roth, Mordell, Vojta, mixed Shimura Zilber–Pink, RH, Artin, or Skolem is obtained.
