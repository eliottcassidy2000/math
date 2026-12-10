# Erdős #25: a divergent first-power edge regime

**PROVED**, for a restricted pair-modulus family. The
[rational-anchor result](erdos25_rational_anchor_polynomial_exceptions_erdos_20261210.md)
removes summable exceptional tails. Here the edge series can diverge:
under a weighted neighborhood condition the unactivated union instead
has full Haar measure, and finite genuine prefixes already force
activated density one. No rational anchor or common polynomial is
needed for the argument below.

Let E be a simple graph on some primes. For each edge {p,q}, include
a rule of modulus pq with one specified residue at p and one at q,
arbitrary and allowed to depend on the edge. Additional rules are
harmless. Suppose
```text
sum_{{p,q} in E} 1/(pq) = ∞,
sup_p sum_{q neighbor of p} 1/q < ∞ .
```
Then the activated union has natural density one (hence also
logarithmic density one). The same conclusion inside a fixed
cylinder n=r mod h holds for rules of modulus hpq requiring that
tag, with all p,q coprime to h: within the cylinder the conditional
natural density of their activated union is one.

## Haar estimate with the overlap term retained

On the profinite integers let X_e be the indicator of the rule
event for edge e. Under the optional tag, work with conditional Haar:
all coordinates at the edge primes remain independent and uniform.
In a finite prefix F of E, put T=sum_e X_e and
A=sum_{{p,q} in F}1/(pq). Then E[T]=A. Disjoint edges are independent.
Two edges {p,q},{p,r} are incompatible if their p labels differ;
otherwise their joint probability is exactly 1/(pqr).
Consequently, writing L_p=sum_{q:{p,q} in F}1/q,
```text
Var(T) ≤ A + sum_p (L_p²/p).
```
The expression allows the harmless extra diagonal q=r when
bounding the ordered overlap pairs. Under the uniform neighborhood
bound B, the sum on the right is at most
B sum_p L_p/p = 2BA. Chebyshev gives
Pr(T=0) ≤ (1+2B)/A. More generally it suffices to have finite
edge sets with A→∞ and sum_p L_p²/p=o(A²).

Each finite family is periodic once n exceeds every selected
modulus. Its natural density is its Haar measure, also after
intersecting with the fixed tag when used. Since these measures
approach one (inside the tag), the same is true for the full
activated union by a lower bound from the finite families. This
argument does not interchange a divergent tail with the averaging
cutoff. If extra unrelated rules are present, the tag conclusion
only asserts full coverage inside that cylinder.

## Nonempty regime and scope

Split a tail of the primes into disjoint finite blocks having
reciprocal mass between 2 and 3 (possible by divergence).
Within each block split its vertices into two sides each of
reciprocal mass at least 1/2 and put in every cross edge.
Then B<=3 and each block contributes at least 1/4 to the edge
series. Label the two sides by residues 0 and 1, respectively,
or choose a different endpoint label on each edge. This is a
divergent unbounded-degree regime, distinct from a weighted-summable
graph. A star with a fixed center and a divergent reciprocal sum
at its leaves shows why divergent edge mass alone does not force
full Haar measure: if the center label is the same in every edge,
membership cannot escape its one residue class.

The proof requires the pair cylinder to be an actual rule (or the
pair plus a single fixed tag); a rule containing those prime factors
and arbitrarily many additional factors need not contain the full
pair cylinder. In that direction this argument is not a replacement
for activated tail trimming, and it leaves unrestricted mixed
first-power rules open.
