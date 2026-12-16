# Prefix-free repairs on translated six-step rails at 3617

The [named-prefix rail](https://github.com/eliottcassidy2000/math/blob/768eecb6a28eeb8560ff838ce07b5d6eb2797476/research/littlewood-gilbreath-3617-six-step-rail-complete-threshold-152.md) has an exact three-part tariff. A separate question is what survives if **none** of the eight prefix sites may be used, and if the rail can be translated before deleting reference tiles. The untouched reference tiles stay in place, and a deleted reference tile cannot be reinserted.

For **every translate of a 193-to-225-site six-step run**, the unrestricted optimum with no prefix is **2k** foreign tiles. This applies to both parities, with the usual restriction that the restored reference coordinate zero cannot be deleted. More generally the same holds for any deleted subset of a parity orbit whose complement in that orbit lies in a cyclic interval of at most 33 rungs. The construction is uniform: put type 6 at the lane-0 slot of every deleted coordinate, and type 0 at every lane-7 slot, using the type numbering of the linked notes. This is the type pair used in the [late named-prefix repair](https://github.com/eliottcassidy2000/math/blob/e5c6eda03e623b98a10de5a66fd84a117c7c68fc/research/gilbreath-3617-exact-six-step-repair-171-through-225.md), but it no longer needs a marked phase or any donated prefix cell. With the actual prefix enabled, 2k is still exact whenever lane 7 at coordinate 6 is not a requested cell, because no other charged cell is in the prefix.

## The six Boolean checks

All deleted coordinates have the same parity. Each foreign tile has an odd displacement from lane 0 to lane 7 and so cannot serve both charged lanes. Without prefix they require k contacts each, giving the lower bound 2k.

Index the parity orbit by rungs in Z/226, one rung for a displacement of six. The six intermediate lanes of the proposed pair have two potential source rungs each. Their offsets from a source to a destination, as residues mod 226, are

| Lane | From type 6, charged in lane 0 | From type 0, charged in lane 7 |
|---:|---:|---:|
| 1 | 151 | 117 |
| 2 | 0 | 192 |
| 3 | 151 | 117 |
| 4 | 118 | 192 |
| 5 | 33 | 225 |
| 6 | 117 | 84 |

For an arbitrary deletion set R and its complement H in the parity orbit, a target x in lane j is missed exactly when x belongs to (H+Aⱼ)∩(H+Bⱼ), with x not itself in H. This is a literal two-neighbor Boolean rule on the complement, not a union bound. Lane 2 is automatic because A₂=0. In the five other lanes the circular distances between the offsets are 34, 34, 74, 34 and 33. Thus the translated hole sets cannot intersect if H fits in 33 consecutive rungs. The named starting phase and prefix never enter this proof. The same literal-seam distinction is used by the [atlas's wheel-bridge card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-ratio-transversal-cubes-and-safe-wheel-bridges.md).

## The 193 cutoff is sharp for a uniform two-type construction

For a proper nonempty interval R, no nonzero translation of R is contained in R: equal sizes would make them identical, but the translated unique first rung must be the actual first rung. If the lane-0 type a is less than 6, it cannot hit lane a+1 in the correct parity; the lane-7 type has nonzero displacement there (or is of the wrong parity too), so cannot fill that lane alone. Hence a=6. If the lane-7 type b is positive, it cannot hit lane 1 in the correct parity, and the type-6 lane-1 displacement is nonzero. Hence b=0.

At k=192 the complement is a 34-rung interval; shift it to {0,…,33}. In lane 6 the target at rung 117 is required, and both source rungs 0 and 33 are in the complement. More generally for a complementary interval of size q∈[34,225], the type-(6,0) pair also fails: when 34≤q≤117 use target 117; when 118≤q≤225 use target q, since q−117 and q−84 both lie in {0,…,q−1}. Thus no uniform pair attains 2k before 193. This is not a lower bound of 2k+1 for nonuniform repairs on shorter prefix-free runs.
