# Exact correction for an isolated asymmetric semigroup hole

Extend [Fermat's two-sided distance bound](https://github.com/eliottcassidy2000/math/blob/fb716dd6e1c29984817edeb27e5583d8fc1ea42d/research/phase-reset-pendant-short-corrections-semigroup-distance.md). Keep its notation: bicyclic core label semigroup S of least positive element s, pendant labels p,q, L=pq, and short correction C=[p]D, with D nonnegative.

Suppose L is missing from S and let L−a and L+b be the nearest semigroup lengths on its two sides. Put g=gcd(a,b), d=a+b−g. Assume p+d<min(s,L), and assume the only semigroup points in [L−d,L+d] are L−a and L+b. Then the exact extra reset span is **p−1+a+b−g**, attained by
```
[p] (1+z^g+...+z^d).
```
This can be strictly above the larger of the two individual distances.

## Upper bound without the isolation assumption

Let F=1+z^g+...+z^(a−g) and E=z^a(1+z^g+...+z^(b−g)), so D=E+F. The identity z^(−a)E+z^bF=D gives
```
[L] D = [L−a] E + [L+b] F.
```
Both box lengths smooth the core by the [semigroup theorem](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md), and both multipliers are nonnegative. The extra geometric factor from the attachment point is nonnegative as well. This proves the general upper bound.

## Directed-cycle lower bound and uniqueness in the isolated case

Any putative correction of degree at most p−1+d lies in the short range, hence is [p]D for nonnegative D. Write d_i=[z^i]D, zero outside its degree range. In Fermat's expression (1−z^L)A D, isolate the coefficients at L+i, where 0≤i≤deg D. Since A is supported in S, A_0=1, and A has no terms in (0,s), nonnegativity implies
```
A_(L−a) d_(i+a) + A_(L+b) d_(i−b) ≥ d_i.
```
In particular every point of the nonempty positive support has an outgoing step of +a or −b within that support. A directed cycle exists. Both steps are congruent to +a mod a+b, so a cycle visits all (a+b)/g residues of a single g-coset modulo a+b. Thus its diameter is at least a+b−g=d, proving the lower bound.

At equality, that cycle must visit exactly all points 0,g,...,d. No point of the support can have both outgoing destinations within [0,d], since they differ by a+b. Therefore the outgoing graph on [0,d] is a partial function; no other residue class can contain a cycle in this interval. Any extra support vertices would need to reach a cycle, but steps preserve residues mod g. Thus there are no extra vertices. If A_(L−a)=A_(L+b)=1, the inequality along the cycle forces all d_i equal. The degree lower bound and matching upper bound do not need the coefficient-one condition.

A strict example is p=2,q=17, core labels 31,39,47,53. Then L=34, a=3,b=5,g=1,d=7; the only semigroup points in [27,41] are 31 and 39, both single labels. The minimum overhead is 8 versus the distance-only bound 6. The product condition uses pairwise coprime integers, not necessarily prime labels.
