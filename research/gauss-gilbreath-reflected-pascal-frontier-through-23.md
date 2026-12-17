# The reflected Pascal staircase through 23 reports via a missing-edge graph

The [reflected-wall code and sharp short budgets](https://github.com/eliottcassidy2000/math/commit/6fd24015add643a8cdd6d3608736c5ec65912d8e) write the input mismatch mask as a Boolean polynomial f invariant under global complement and identify its nonconstant monomial count with the trace. [Euclid's affine circuit theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/4030be9431905710638708abfac7a3783d7c0eea) rescales one class of witnesses. Here is a lower bound over **all** masks, with no affine assumption, and a shorter proof of the first rungs.

For a length K=2^m binary strip, m≥7, equal original endpoints, and a nonzero mirror defect, the exact lowest number of mismatched pairs allowed by each report budget is:
```
reports allowed         2–3     4–5     6–9    10–13   14–21   22–23
minimum pairs          K/4     K/8    K/16    K/32    K/64   K/128
```
Equivalently the least ANF sparsity for bit-complement invariant polynomials of degrees 1 to 6, zero at the origin, is 2,4,6,10,14,22. Degree seven needs at least 24.

## Compress to one more variable than the degree

If f has degree j, select a marked top monomial on j variables. Identify *all* remaining variables with one new bit z_0. This preserves complement invariance, origin zero and the degree: setting z_0=0 preserves the selected top coefficient. It never adds monomials. Thus for every lower bound one can use n=j+1 bits, irrespective of the original width. If there were no other variables the new bit may simply be left unused.

Each degree-(n−2) coefficient of f(z+1)+f(z) is the sum of the two incident top supports. Thus the top supports of degree n−1 occur all together: all n of them are present. Record each degree-(n−2) term by the *pair it omits*. These pairs form an ordinary graph G. In a coefficient whose complement is a triple C, the n−1 terms contribute 3≡1 and the degree-(n−2) terms contribute the number of edges in G[C]. Every triple therefore spans an odd number of edges. Fix a vertex and read its incident edge bits: in the complement graph, the even triangle condition forces precisely the edges of a cut. So G is the union of two cliques. Either part may be empty. This works for n≥3; degree one is directly the invariant z_1+z_2.

Now the top two layers cost at least
```
n + binom(floor(n/2),2) + binom(ceil(n/2),2).
```
The whole report count is even because f(0)=f(1). For the next constraint, take a coefficient whose complement is a four-set. The top layer contributes 4≡0. G contributes 1 exactly when the four-set splits 1/3 or 3/1 across the cliques. A degree-(n−3) term corresponds to an omitted triple; it toggles every four-set containing that triple, exactly n−3 of them. Lower terms cannot influence these comparisons.

## Exact degree bounds through six, and the seventh exclusion

- n=3,4: top plus graph already cost 4,6. n=5: the lower bound is 9, rounded up to 10.
- n=6: through 12 reports the only affordable graph is 3+3 with six edges, leaving no spare term. A four-set of type 1/3 already gives a nonzero coefficient, so the even lower bound improves to 14.
- n=7: through 20 reports, only splits 3+4 (nine edges) or 2+5 (eleven) are affordable. The latter gives twenty odd four-sets and at most two available missing triples, which toggle at most eight. The former gives sixteen odd four-sets and leaves at most four missing triples. Equality would require every chosen triple to have all four of its extensions odd and their extensions disjoint. Only one triple has this property: all three vertices of the smaller clique. Indeed a pure triple of the larger clique has a same-clique extension, and a mixed triple has a 2/2 extension. Thus 20 is impossible and 22 is necessary.
- n=8: through 22 reports, only 4+4 (twelve edges) or 3+5 (thirteen) could occur. There are respectively 32 or 35 odd four-sets, but at most two available triples, toggling at most ten. Thus degree seven needs at least 24 reports. For n≥9 the top-plus-graph bound alone is at least 25.

Attainment at n=2,3,4,5,6,7 comes from asking for one balanced pattern on those coordinates or its complement. Its degree is n−1: the two leading monomials cancel and the n next highest monomials have coefficient one. Its monomial count is 2^floor(n/2)+2^ceil(n/2)−2 by the elementary binomial-subset expansion, and its truth-table weight on m bits is exactly 2^(m−j). The elementary Reed–Muller lower bound from the original note converts the maximal possible degree at a budget into exactly the displayed minimum pair count. In particular no non-affine departure evades these six observed rungs. No optimality is asserted past report budget 23.

## Small symbolic replay

Checking every clique split for n=3,...,9 gives the exact first-layer counts. In the n=7 and 3+4 case, among all 35 triples only the triple in the smaller clique has four odd extensions; the other 34 have fewer. The associated executable is a direct combinatorial check independent of the inductive polynomial interpretation.

Archive transfers, not premises: [Latin pooled counts](https://github.com/eliottcassidy2000/math/commit/1bbf457f07dc04921ea7d0d8d7009e4240f71493) turn three named reports into exact recovery costs; here triangle parity forces the graph cut. [Fermat offset larger sieve](https://github.com/eliottcassidy2000/math/commit/58b01f230b58b6873700d5e35544bcbbb8dfda99) keeps a full grouped constraint rather than only a nearest-neighbor test; here the four-set layer is essential. [Young staircase deformation](https://github.com/eliottcassidy2000/math/commit/87706e843081a0c924398e7f65a86f9cf5e53d0e) keeps track of the cost of moving one marked layer, mirrored in the plateaus of this exact report frontier. The result is about binary collars, not about a forward bound on the prime wall.
