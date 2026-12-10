# The curved Habiro scalar gap at every wild cyclic height

Let R be Fermat's characteristic-p curved model and E its largest scalar field. This extends [the split Artin–Schreier gap](https://github.com/eliottcassidy2000/math/commit/0d00bdae4d3f6bb601b027499b5e8a81c4a5e55e). Work with ordinary algebraic étale cohomology and constant coefficients, not coherent cohomology or the actual normed chart.

Write H_k(A)=H¹_et(Spec A,Z/p^k) and Q_k=H_k(R)/H_k(E). For every k≥1:
* H_k(E)→H_k(R) is injective, and Q_k is a free Z/p^k-module of rank continuum.
* Every nonzero relative marked degree-p character has a coherent lift to a Z_p tower, whose degree-p^k cover is connected and cannot descend as a marked cover from E, at any k.
* The inverse limit of the relative character groups is noncanonically the p-adic completion of a free direct sum of continuum many copies of Z_p. The p-adic inverse-limit topology here is distinct from the curved topology.

## Identify the entire first relative quotient

Use [the primitive-ray normal form](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e4). Let N be the space of admissible coefficient families on primitive lexicographically negative exponents (a,b), ordering the u-index a first. Let N_bdd be the subspace whose u-indices admit a common lower bound. Then
```
Q_1 = N / N_bdd .
```
Indeed H_1(R) has a constant component and this primitive ray component. The constant comes from E. For an element of E the negative-ray representative is obtained by dividing exponent pairs by p-powers, which never decreases an already nonpositive u-index; its support therefore remains bounded below in a. Conversely every family in N_bdd is already an element of E by definition. Fermat's explicit sequence injection shows that Q_1 has cardinal continuum, and hence dimension continuum over the finite field F_p.

In the curved support topology the subspace N_bdd is dense: finite truncations approximate every admissible family, and every finite truncation is bounded. Thus this relative topological quotient is indiscrete. Its algebraic size and its p-adic tower should not be mistaken for detectable classes in Hausdorff continuous linear targets of the curved quotient.

## Preserve the relative class while increasing the deck order

The Artin–Schreier sequence over the affine schemes gives H²_et(A,F_p)=0 for A=E,R, since higher cohomology of the additive structure sheaf on an affine is zero. Induction with the coefficient sequences gives H²_et(A,Z/p^k)=0 for every k. Both schemes are connected (a field and the curved domain), so all H⁰ reductions of these constant coefficients are onto. The sequence of constants with injection x↦p^j x and reduction modulo p^j then gives
```
0 → H_i(A) → H_(i+j)(A) → H_j(A) → 0.
```
At k=1 scalar injectivity is Fermat's moving-window argument. The exact sequences inductively give it for all k by a diagram chase. Taking relative quotients in the diagram yields
```
0 → Q_i → Q_(i+j) → Q_j → 0.
```
All maps are induced by the corresponding maps of coefficient groups. In particular multiplication by p^j on Q_k is reduction to Q_(k−j) followed by its injection back into Q_k. Thus im(p^j)=ker(Q_k→Q_j), and ker(p^j)=p^(k−j)Q_k for 0≤j≤k.

Choose an F_p basis indexed by I of Q_1 and lift each element compatibly through the surjective transitions Q_k→Q_(k−1). At each k these lifts form a module basis. They generate since any class can first be matched by a finite combination modulo p, and the remaining class belongs to pQ_k, allowing finite induction. If there were a nonzero finite relation, take the least p-valuation j of its coefficients and factor out p^j. The remaining combination lies in ker(p^j)⊂pQ_k for j<k, contradicting independence modulo p. This proves freeness and identifies the transitions with coordinatewise reductions under the chosen basis.

## Closed-form inverse limit and tower interpretation

The inverse limit is
```
{(z_i)_(i∈I) ∈ Z_p^I : for every k, only finitely many z_i∉p^k Z_p}.
```
That is the p-adic completion of the direct sum, not the unrestricted product. Since the H_k(E) transitions are onto, inverse limits of 0→H_k(E)→H_k(R)→Q_k→0 remain exact: to lift a coherent relative family, choose successive lifts and correct each discrepancy by a compatible scalar lift at that stage.

For a coherent family projecting to a nonzero element of Q_1, choose such a coherent absolute representative. Its mod-p character is nonzero and each higher character is surjective, since the only proper subgroups of Z/p^k map trivially modulo p. Thus all finite-level marked torsors are connected. If even one level came from E, its mod-p reduction would come from E, a contradiction. The usual finite-level dictionary between constant cyclic torsors and characters of the algebraic fundamental group identifies the coherent system with a continuous character to Z_p. This does not assert anything about the actual analytic chart's coverings.
