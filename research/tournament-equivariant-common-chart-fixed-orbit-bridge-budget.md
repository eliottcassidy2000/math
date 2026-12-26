# Equivariant bridge budget for a common strict Hamilton chart

26 December 2026. Extend the [exact non-equivariant agreement path-cover stabilization](https://github.com/eliottcassidy2000/each-problem/commit/ab3737b1b5707a8d1449f5622ee11f08ee1cd331). Given two named tournaments with a common odd automorphism group G, **there is no need to multiply the bridge budget by |G|**. Fixed bridges alone cost at most twice the nonequivariant optimum; allowing copied old vertex orbits gives a further universal n-vertex bound. Both preserve every old arc and the actual named edit set.

## 1. Fixed-only exact price

Let T,U be tournaments on the same n vertices V with common G action. Let A=T∩U be the oriented agreement graph; let c be its minimum number of vertex-disjoint nonempty directed paths partitioning V. For an *ordered* directed path cover C=(P1,...,Pr) of A, write (u_i,v_i) for the tail of P_i and head of P_(i+1). Mark the G-orbits of both endpoints. Define
```
w(C)=sum_(i=1)^(r-1) [1+1{G u_i=G v_i}].
```
Then the **exact** minimum number of added vertices, all individually fixed by G, to make the two augmented tournaments share a Hamilton path is
```
min_C w(C),
```
where the minimum runs over all ordered path covers, not just minimum-cardinality covers. In particular it lies between c-1 and 2(c-1).

Necessity: remove all the fixed added vertices from a common Hamilton path, retaining its maximal old runs. Those runs form an ordered path cover of A. Each gap between runs had at least one new vertex. If its old endpoints belong to one G-orbit, a single fixed bridge b cannot give u->b->v: any orientation between b and that orbit must be constant. At least two fixed vertices are needed in this gap. Sum the local necessities over every gap; any extra vertices at the ends cost additional vertices, not less.

Sufficiency: for a gap between distinct old orbits add one fixed b, orient the whole tail orbit toward b and b toward the whole head orbit. These prescribe consistent orientations. For a same-orbit gap add a,b fixed, orient all old vertices toward a, and b toward all old vertices, and put a->b. In both constructions orient the unused old/new pairs arbitrarily but uniformly by old orbit. All new/new orientations not already specified can be arbitrary and identical in the two augmented tournaments, since the new vertices are fixed. Concatenate the old paths and the corresponding bridges. This uses exactly w(C), respects the two old tournaments, and preserves every given automorphism.

Notice that a common Hamilton word is itself a fully named ordering and cannot be fixed pointwise as an ordered word by a nontrivial group moving its vertices. The assertion is equivariance of *both augmented tournaments and their agreement graph*, not equivariance of an individual path choice.

## 2. One copied orbit may provide all its needed bridges

A second construction can do better while still avoiding |G|. For a given ordered path cover choose some G-orbits O of the old tail endpoints and introduce a single copied orbit O'={b_u:u in O}. Give G its natural copied action. For all old vertices v prescribe
```
u -> b_u,
b_u -> v   for v != u.
```
This is equivariant by equality of named vertices. A needed bridge from u to any distinct v can use b_u. Each old path has a distinct tail so distinct gaps use distinct b_u; no multiplication by the number of joins in the orbit is needed.

For new-new pairs choose any G-invariant tournament, used identically in both extensions. Such an orientation exists for any finite odd-order G-action: an orbit of unordered pairs cannot contain an element of G swapping its two endpoints, since that element would then have even order. Choose one oriented representative of each pair orbit and transport it. The prescribed old/new directions and any fixed bridges from section 1 are invariant separately, so they can coexist. After concatenating the old path cover along the chosen bridges, some extra copied vertices may be unused. They induce a tournament and have all cross arcs common to both augmented boards, so take a Hamilton path on them and head-merge the two paths. This retains every old vertex and bridge, and completes a literal common spanning path.

For each old orbit O let a_O be the sum of the fixed-only costs of gaps with tail in O. Copy that orbit if |O|<a_O, otherwise use the fixed bridges individually. It follows that an equivariant stabilizing chart exists with at most
```
min_C sum_O min(|O|,a_O)
<= min(n, 2(c-1)).
```
Every intermediate arc and every old edited pair remains named. In particular no general factor of |G| is required. The displayed mixed budget is an upper bound, not an assertion it equals the optimum among all possible G-sets added to the tournaments.

## 3. Sharp separation in a prime regular action

Let p>=3 be an odd prime. Take a translation-invariant tournament T on C_p, and U its converse. The same G=C_p acts regularly on the old p vertices. The agreement graph is empty (c=p), so the unrestricted bridge minimum is p-1. Under fixed-only bridges every old gap has endpoints in the same orbit and needs two fixed vertices; the optimum is 2(p-1).

For the fully equivariant problem with arbitrary new G-action, any new set of size <p consists only of fixed points (orbit sizes are 1 or p). That cannot supply the fixed-only optimum. The copied-orbit construction uses exactly p new vertices and attains an equivariant path, so the unrestricted equivariant optimum is **exactly p**. The example distinguishes the three prices p-1, p, 2(p-1) without requiring p·(p-1) new sites. To see the explicit path, list the old labels in any order and insert b_u immediately after each old u, including the final one. Every required step is common, and translation invariance of all new incident arcs is explicit.

## 4. Archive scope

The [non-equivariant bridge theorem](https://github.com/eliottcassidy2000/each-problem/commit/ab3737b1b5707a8d1449f5622ee11f08ee1cd331) computes c-1 only when bridge vertices have freely chosen orientations. The [exact-order solvable cover tower](https://github.com/eliottcassidy2000/math/commit/b5ef3b6e7eae78a9a706a23e6ecc5b101c6ee019) realizes named odd group actions, but does not require or construct these common Hamilton charts. They are complementary constructions. The [rooted strict-spine register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) retains the actual chosen terminal ports before projecting to an ordinary class. The endpoint orbit in section 1 is precisely the missing mark for an invariant fixed bridge.

We preserve the original labeled edits and common G-action; we do not claim that the augmented unlabelled metric still has the same distance, that a single Hamilton word is G-invariant, or that the minimum mixed G-set is completely classified. The next problem is an exact lower bound for arbitrary orbit sizes and partial agreement, perhaps by combining the orbit tail/head incidence constraints with a path-cover quotient. Ordinary Collatz and Gilbreath are unrelated open targets.
