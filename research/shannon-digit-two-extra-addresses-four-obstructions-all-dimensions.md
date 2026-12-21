# Exactly four minimal digit obstructions just above a power of two

This extends [the five-mark nine-history cutoff](https://github.com/eliottcassidy2000/math/blob/879b538f85ec0c8096a6c698f20969ebf0c4a4ec/research/shannon-gilbreath-five-marks-nine-history-local-cap38-onset.md) and [Euler's minimal-obstruction synchronized history](https://github.com/eliottcassidy2000/math/blob/08c29596c9132649b8f6dfd491e71b8c072a2d14/research/euler-gilbreath-boundary-history-pair-language.md). It replaces the finite near-cap obstruction enumeration by an exact all-bit-depth theorem.

Let m≥1, D_m={0,...,2^m+1}, and ask for the exact unknown element of S⊆D_m using individual adaptively chosen bits. A full obstruction requires m+1 bits in the worst case. Write each word as (h,z,l), with h the new high bit, l the last bit, and z∈{0,1}^(m−1). Only z=0 can have h=1.

**Theorem.** There are exactly four inclusion-minimal full obstructions: two stars of size m+2, and two nonstars of size 2m+1. Each is indexed by a=0 or 1. In decimal notation:
```
Star_a = {a} ∪ {a XOR 2^j : 0≤j≤m};
Fork_a = {a, 2^m, 2^m+1} ∪ {2^j,2^j+1 : 1≤j<m}.
```
In particular the star contains both low origins 0 and 1 and one upper hub; the fork contains one low origin, both upper hubs, and both versions of every other low unit. A set S requires all m+1 digits iff it contains one of these four sets.

## Proof

For a domain with just one extra high value (h=1,z=0), full digit depth is equivalent to containing the upper hub, matching low hub and every lower unit neighbor of the hub. Indeed if the two matching hubs aren't both present, the lower bits alone distinguish everything. If they are present but some low unit neighbor is missing, query all other lower bits first; the all-hub transcript needs only the high bit, while every other branch cannot contain the high value and needs at most the remaining low bit. Conversely the complete star forces every bit along the hub transcript. XOR translation of the lower bits moves this argument to any hub address.

For m=1 the theorem is the familiar four triples of the two-bit square. Suppose m≥2 and induct on d=m−1, the number of z bits. Full depth is equivalent to each possible first bit having at least one answer branch that still requires all remaining bits, by ordinary optimal decision-tree recursion.

Query l first. At least one branch l=a must be full; its domain has only one extra high value, so the one-hub theorem forces (1,0,a),(0,0,a), and (0,e_i,a) for every z-unit e_i. If (0,0,1−a) is also present, the star is complete. Otherwise the only lower origin is a. Both upper hubs are necessary: with just one, the one-hub criterion on the original domain would force the omitted opposite lower origin.

If d=1, querying h must leave a full two-bit lower fiber; since there is only one lower origin, both lower z-unit values must occur. This gives the fork. If d≥2, query any z bit. The branch z_i=1 has h known zero and cannot require every remaining bit, so the branch z_i=0 must still be full. It is a smaller instance of the same problem. No star is possible because one low origin is absent; by induction both labels of every unit e_j with j≠i must be present. Varying i forces both labels for every unit, which is precisely the fork.

Conversely a fork is full. Query l and retain branch a: it is a one-extra-hub full star. Query a z bit and retain zero: it is the smaller fork. Query h and retain zero: the lower family {one origin, both labels of every unit} itself has full d+1-bit depth. This last assertion follows by induction: querying l retains the ordinary unit star on branch a, and querying a z bit retains the same lower family in one fewer z dimension (base d=1 is a three-point square). Thus every first bit has a full remaining branch. The stars are full by their hub transcript. The four listed sets are pairwise incomparable, proving minimality.

## Closed census, and exactly which coordinates matter

The only relevant lower addresses have z-weight 0 or 1. There are 2+2d such positions plus two upper hub addresses; all other 2^m−2m positions can be freely included or excluded without affecting the full-depth property.

If both lower origins are included, a hard family must contain at least one complete star; inclusion-exclusion on the two choices gives 2·2^(d+1)−1=2^(d+2)−1 possibilities on the remaining relevant sites. If precisely one lower origin is included, the fork is forced (one possibility for each of two origins). If no lower origin is included, there is no full family.

Therefore the exact number of subsets of D_m requiring m+1 physical digits is
```
 (2^(m+1)+1) · 2^(2^m−2m).
```
For m=1,2,3,4 this is 5,9,68,8448, respectively. Direct full subset decision-tree replay checked all subsets for these small m. For m=4, the two nonstars are the nine-point obstructions at normalized cap18 (even C36); they are not captured by a search exclusively for six-point hub stars. For arbitrary future caps C=2^(m+1)+4, these four minimal sets are all one needs to label the terminal tuples in the backward history language. At C=2^(m+1)+2 there is only the one-hub star. This is a digit-obstruction theorem, not a claim that every minimal set is reachable from any specified number of Gilbreath marks.

Three archive lenses:
- [Four-vertex diagonal flips](https://github.com/eliottcassidy2000/math/blob/5d9469d35693b065f8bdfb8913c454caa018684c/05-knowledge/results/hn_interiors_atoms_tilings_20261113/README.md) use two binary orientations to reach four tournament classes. Here the four minimal patterns are two choices of a named shore and two kinds of obstruction; the correspondence is a common two-axis construction, not an identification of tournaments with the digit family.
- [Petersen pentagon star completion](https://github.com/eliottcassidy2000/math/blob/5d9469d35693b065f8bdfb8913c454caa018684c/research/moore-petersen-completion-and-chordfree-pentagon-star.md) distinguishes independent valid petals from overlapping closures. The fork requires two low labels for every unit petal, not merely its number of points.
- [Fermat orientation probe tradeoff](https://github.com/eliottcassidy2000/math/blob/5d9469d35693b065f8bdfb8913c454caa018684c/05-knowledge/results/slack_seminar_fermat_orientation_probe_tradeoff_20261209.md) has a 2M+1 product threshold from a paired orientation. Here the larger minimal hard family has 2m+1 distinct named points. It is a structural counting echo, with no implication for Fermat primality.
