# Twisted cyclic-triangle core extraction and the full marked module law

Cycle 53/223, 000038 (source protocol excluded; manifest title only). Extends [canonical A000568 triangle pruning](https://github.com/eliottcassidy2000/math/commit/ea064baccb63d82c17291b9fdbecc800deb252fa) to the converse rail, and the [named involution triangle first moments](https://github.com/eliottcassidy2000/math/commit/52ad79762a0899c3d2210a968ffba65a515ce8c7) to every order.

## Exact twisted inverse
On a tournament fixed by a specified anti-map α, the family of cyclic triangle modules is disjoint and α permutes it. Sum over all α-invariant subfamilies, giving a sign minus for each SELECTED α-orbit of modules, not each selected module. This is (1−1) per orbit and eliminates every non-core board even if module orbits have even length. In ordinary Burnside all orbit lengths are odd, so the older sign per module works; the converse rail needs a genuinely different receipt.

Contract the selected modules to a quotient. The induced α is an anti-map and selected quotient vertices form an invariant subset. Conversely inflate each selected vertex to a cyclic triangle. For each selected vertex the internal labeled triangle has two possible senses, and its map to the next selected triangle has three anti-isomorphisms. All these factors cancel the new labeling denominator 3!=6. More formally for a quotient of m abstract labeled slots and s selected slots, assign disjoint fresh sets of labels of sizes 3 or 1 in n!/(3!)^s ways, then divide by m! for quotient relabeling and by n! for Burnside. Multiply by 2^s·3^s. Hence the twisted core inventory is exactly
C_sc(x) = Σ_(anti-allowed λ) [2^O(λ)/z_λ] Π_j (x^j−x^(3j))^m_j.
Here anti-allowed means at most one singleton and every other part 2 mod4. O(λ) is its unordered edge-orbit count, z_λ=Π j^m_j m_j!. A factor x^j is a nonselected quotient orbit and −x^(3j) an inflated orbit. No even-orbit sign ambiguity remains.

Exact coefficient replay through 13:
n = 0,1,2,3,4,5,6,7,8,9,10,11,12,13.
S_n = 1, 1, 1, 2, 2, 8, 12, 88, 176, 2752, 8784, 279968, 1492288, 95458560.
C_sc = 1, 1, 1, 1, 2, 6, 11, 78, 172, 2650, 8752, 276976, 1491602, 95167912.
Independent direct enumeration of all actual anti-fixed labeled boards for n≤7 agrees exactly. At n=5 the self-converse cores are 6 of 8; size6 has 11 of 12. This is not the ordinary core sequence.

## Recursive converse decorations
The ordinary cyclically ordered ternary tree series from the prior pruning is T=x+(T(x)^3+2T(x³))/3. Write B(x) for self-converse tree decorations. At a node the reflection exchanges two children (a tree and its converse) and fixes one self-converse child. Twisted Burnside over the three rotations gives B=x+B(x)T(x²), hence B=x/(1−T(x²)). This is an exact rule of a single fixed spine with paired side branches, not an arbitrary ternary tree. For each core C, its anti-map cycle index gives decorated self-converse boards by assigning B(x) to a fixed singleton and T(x^j) to each even cycle of length j. Sum over anti-maps and divide by |Aut(C)| before summing over cores. This is the counterpart of the ordinary decoration cycle-index composition. It retains the marked conjugacy action; knowing only the count of cores would not suffice.

## All factorial moments under a fixed physical reversing involution
For n=2m+ε, fix an involution τ reversing arcs and choose its fixed board uniformly. Let X count unordered exchanged pairs of cyclic triangle modules and Y count invariant cyclic triangle modules. The latter is ≤ε since disjoint invariant triples would each need a singleton. Distinct cyclic triangle modules are disjoint, as established by the prior core theorem. For k≥0, f=0 or1 with f≤ε and 3k+f≤m,
E[binom(X,k)binom(Y,f)] =
 (m)_(3k+f) 4^k/(6^k k!) ·
 2^[(m−2k−f)²+ε(m−2k−f)+k+f−m²−εm].
Proof: choose f invariant triples (one pair plus singleton when f=1), and k groups of three remaining τ-pairs, choosing their endpoint split up to converse (four choices). Contract them. The smaller quotient has m−2k−f pairs and the same singleton parity; each inflated exchanged pair or invariant triple has exactly one independent orientation bit. Counting all quotient boards gives the displayed exponent. Every named selection counted is disjoint and no additional module exclusions are imposed. Substituting into the binomial-moment generating function E[(1+x)^X(1+y)^Y] gives the full joint distribution by coefficient translation, not merely first moments.

## Archive joins
- [Ordinary triangle pruning](https://github.com/eliottcassidy2000/math/commit/ea064baccb63d82c17291b9fdbecc800deb252fa): the old sign per selected module is inadequate at even anti-orbits.
- [Synchronized triples and transversal modules](https://github.com/eliottcassidy2000/math/commit/6b725dfb4d10a9979243d9c9ccb2deb57b8a39b9): strong modules versus mere simultaneous rotations.
- [Shared-edge carries count actual module chains](https://github.com/eliottcassidy2000/math/commit/729eebd82b3bc00e40b411e7f6b95066f3757e34): retain actual module inventory, not just cycle length.
This resolves the cyclic-triangle part of the converse decomposition, not the arbitrary core inventory, Chan–Pak, or an open arithmetic conjecture.