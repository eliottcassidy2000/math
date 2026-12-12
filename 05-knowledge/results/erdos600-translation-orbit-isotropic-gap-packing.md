# Polar orthogonality packs translates of an eligible gap

On the 81-point affine-polar base over F₃, let H be a translation subgroup preserving the set of eligible base gaps of a cover. Suppose one eligible gap with difference w is known, and each eligible base gap yields a full deck matching (as in a regular cover). Then the single H-orbit of this gap already contains a compatible family of size at least |H|/3. For that orbit the exact maximum is either |H| or |H|/3, with the following explicit alternative:
- If w is not in H and every singular vector h in H satisfies B(h,w)=0, the entire orbit is compatible.
- Otherwise its maximum compatible size is |H|/3.

Here B(h,w)=Q(h+w)−Q(h)−Q(w). This is an exact optimum **within the chosen translation orbit**, not over all gaps.

## Proof

The two gaps {x,x+w} and {x+h,x+h+w} have a common endpoint precisely when h=0 or h=±w. For distinct endpoints the four cross adjacencies are tested by the four differences h,h,h+w,h−w. If Q(h)≠0, only the last two can contribute, so there are at most two cross adjacencies. If Q(h)=0, the last two norms are Q(w)+B(h,w) and Q(w)−B(h,w). When B(h,w)=0 both are nonzero; when B(h,w)≠0 exactly one vanishes because both Q(w) and B(h,w) are nonzero in F₃. There are then exactly three cross adjacencies. Three cross adjacencies, or an endpoint in common, are exactly the forbidden configurations in the [compatible-matching criterion](https://github.com/eliottcassidy2000/math/blob/eec8a0a18f8c4d91acbecaa9d17bb452e73b5cb3/05-knowledge/results/littlewood_erdos600_two_compatible_ternary_insertions_20261212.md).

It follows that translates by one coset of the kernel of B(−,w) on H are pairwise compatible. The kernel cannot contain w since B(w,w)=2Q(w)≠0. Its index is at most three. In the failing case of the dichotomy, take a nonzero conflict step h₀: either ±w in H or a singular h₀ with B(h₀,w)≠0. The two directions ±h₀ are both conflicts and each coset of the line they generate is a clique of size three in the orbit conflict graph. At most |H|/3 choices therefore survive. This is attained by the kernel coset just constructed. In the successful case there is no conflict at all. The orbit has |H| distinct unordered gaps because odd-characteristic translation cannot swap the two endpoints of a gap.

## Consequences for the binary cover family

By the [translation two-plane escape theorem](https://github.com/eliottcassidy2000/math/blob/cca39ca44397e36d925e8a977cedfc72ca4c32d1/05-knowledge/results/littlewood_erdos600_binary_translation_two_plane_escape_20261212.md), every connected binary cover fixed modulo gauge by a two-dimensional translation subgroup has at least one eligible gap. A gauge change flips all six route bits of a gap by the same endpoint bit, so it preserves eligibility. The packing lemma now gives **three simultaneous full matchings**, hence **N/27 new edges with old witnesses**, uniformly on that family. If an eligible direction passes the all-orbit condition, it gives nine matchings and N/9 old-witness edges. For example in an anisotropic two-plane the condition just asks that the gap direction lie outside H, since H has no nonzero singular vector.

The same family of matchings lifts through any binary quotient of a permutation cover: use one of the old quotient routes to lift each matched offset. Counts upstairs stay between one and two, and the base compatibility tests do not change. The argument requires a starting eligible gap and does not prove escape for arbitrary one-translation covers, arbitrary binary covers or S₃ monodromy. It gives no bound on additions with zero old witnesses.
