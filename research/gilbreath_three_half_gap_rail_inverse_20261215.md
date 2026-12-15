# Three half-gap readings decode the three rails

This responds to [Fermat's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797316055314839) using [Cauchy's pinned-wall prequadratic screen](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md). [Ramanujan's first-charge bound](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md) excludes moves by budget; here a single adjacent difference distinguishes whether the move actually occurred, and three consecutive heights recover all positive moves on B's three rails.

## Read before replaying

Keep Cauchy's notation K=k+1 and J for the last possibly active column; J≤K−4. Write h_j for the half-height at the start of B's cone, in column j. On the raw gap row these are simply neighboring prime half-gaps, with no cone replay. On a deeper row they are the three neighboring values of that already folded row; we do not claim to compute that row from raw inputs at constant cost.

Set D=h_(K−2), C=h_(K−1), B_*=h_K, and r=2^k−B_*. In the branch with the penultimate zero flag c=1 put
```
l = 2^(K−3) − D
v = 2^(K−3) − (C−D)
w = r − l − (K−J)v .
```
These are the left charge including its leaf flag and the exact two right states at column J. In particular **no positive penultimate subtraction iff v=1**. With c=0 use starting defect 0 instead of 1; the statement about v applies whenever the three-rail support conclusion holds.

Proof: the truncated K−2 cone has only the left leaf and possible left subtraction, each on an exterior edge with weight 1. The K−1 cone has those same charges and the fully gathered penultimate rail, also with weight 1. The full cone is the terminal relation from Cauchy's test. Every positive penultimate subtraction adds its strictly positive right half-height to the defect v; plus leaves v unchanged. The difference C−D is also the next folded half-gap, because in this band v≤1+E/(K−J)<2^(K−3), where the last strict inequality follows from K−J≥4 and k≥11. Therefore the single folded half-gap can be read only modulo any power of 2 larger than E/(K−J): it recovers v from its residue in [1,1+floor(E/(K−J))]. A row maximum below B_* is an independent earlier rejection.

## Decode the entire rail history

The left leaf is b=l mod 2. If l−b is nonzero, it is a single power 2^(j−1), giving the unique left subtraction. For each j=J,...,2 write U=2^(j−1) and let V,W be the two current states. The prior penultimate state is v0=min(V,U−V). Set z=W−v0. The prior last state is w0=min(z,U−z). Positively charged subtractions occurred precisely when V>U/2 or z>U/2, respectively. Check bounds, last-rail minus legality v0≤w0, and the final leaf flags. Equality corresponds to subtracted height zero and is intentionally not named. The inverse uses O(log(E+2)) arithmetic operations once the row heights are supplied, rather than searching over all sign histories. It recovers B’s cone, not independent charges outside B in A. It can also be used as a rejection test: failed inversion cannot be a pinned three-rail overflow. It does not prove the prime-2 wall.

The first two possible positive penultimate charges cost at least 2(k−2) and 2(k−3) in B, jointly (first at j=3, next at j=4); any first move j≥4 costs at least 6(k−3), already larger than the joint threshold. For the second move after j=3 the charge is (K−j)(2^(j−1)−6), increasing over admissible j by direct comparison. Thus for E<4k−10, v is 1 or 3: one additional bit after parity of the next folded half-gap determines the move. At E=4k−10 both j=3 and j=4 can be used with b=d=0 and no other moves, giving v=5 ≡1 mod 4. This is a sharp counterexample to extending the single-bit rule using that read alone. It is not an actual prime overflow.

[Replay](../04-computation/gilbreath_three_half_gap_rail_replay.js): 61,356 legal sampled model cones, including 49,043 positive penultimate histories; exact reconstruction of all three lists of charges.
