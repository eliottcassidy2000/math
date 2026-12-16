# A product bound for disjoint wheel obstructions without background

The [sharp matching of ten forbidden pairs](https://github.com/eliottcassidy2000/math/blob/95bcf99acfa38a6896192ac139ff7eeb956df3c5/research/gilbreath-no-background-exact-ten-disjoint-forbidden-pairs.md) uses every transversal, not just pairwise intersection checks. Here is a general invariant for unequal-size forbidden groups. It applies to full or alternating width-eight continuations on a common prefix.

Let disjoint branch sets E₁,…,E_d have sizes r₁,…,r_d. Suppose a particular prime p witnesses failure of *each* group on its own, but every selection of branches that contains none of the complete groups is globally admissible. In particular, all selections obtained by keeping all but one branch in each group pass that prime. Write H for the holes of the fixed prefix at p. Then
```
product_i r_i ≤ |H|,
product_{j≠i} r_j ≤ 8 for every i.
```
The second inequality prices one physical branch, not the whole wheel, and can be strictly stronger.

**Proof.** For each tuple of omitted branches (one per group) choose a surviving hole. Each group covers H by itself, so the hole lies in at least one branch of every group. In this selection all of those branches must be omitted. Thus it is private to the named omitted branch *within each group*, and it cannot certify a different omission tuple. This injects the tuples into H. Fix the omitted branch in group i while varying all other omissions. The corresponding distinct holes must all be covered by this one branch, which adds at most eight addresses beyond the prefix. This proves the second inequality. Unlike the usual one-group identity-minor test, the witness addresses are indexed by a product of omissions.

## Consequences without any geometry or enumeration

- At a single prime at most four disjoint forbidden pairs coexist by the general incidence bound (the actual width-eight sieve is stricter at the relevant small primes).
- At most two disjoint forbidden triples can be witnessed by one prime while every cross-group maximal choice stays admissible.
- If any group has ≥9 branches, its witness prime cannot witness any other disjoint group at all. More generally, for a clutter of disjoint minimal forbidden r-sets, r≥9, assign each set a prime where it fails. Every assigned prime is distinct, exceeds r (it needs r private holes besides the already visited seam), and is at most 17+8r by address count. Hence such a no-background clutter has at most π(17+8r)−π(r) groups. This obstruction does not apply to the [universal construction with a fixed background bank](gilbreath-wheel-obstruction-complex-universal-with-background.md).

The bound is exact as an abstract incidence constraint: place one hole at every point of E₁×⋯×E_d, and let branch x in Eᵢ cover the coordinate slice with i-th entry x. The only minimal covers are the d groups, and each branch uses exactly the second displayed number of holes. That construction is **not** a claim that every such product incidence table can be embedded by actual multiplication progressions on a prime wheel; the sharp ten-pair calculation shows why the geometry adds restrictions.
