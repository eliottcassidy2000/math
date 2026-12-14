# Two different sharp rectangle budgets for the Erdős #25 Ferrers chart

[Euler's product-chain theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/67c5e60403e60481083fa7e600afeca72ea5adbc) brackets r separately nested right-bank profiles using O(ε^(−r)) global rectangles at Haar excess ε, and applies the marginal transfer to prove the logarithmic density in that class. The exponent r of a **global** bracket is optimal uniformly, even for finite arithmetic boards from independent banks. By contrast one fixed right section needs only O(ε^(−r+1)) boxes, also sharp when r≥2. A section-by-section saving does not remove the cost of which left profile is active.

Here “rectangle” allows an arbitrary measurable left factor, with a single anchored lower box on the right, in the ordered interval coordinates representing the nested right banks. An upper bracket is required to contain the original board up to a Haar-null set; excess is measured in that same product Haar chart.

## Global lower bound

First use the geometric model in which the left coordinate t is uniform on [1/4,3/4]^r and its section is exactly [0,t_1]×…×[0,t_r]. Let an upper bracket use K right boxes with endpoints b^(1),…,b^(K). For almost every t some box present at t must have b^(i)≥t coordinatewise: otherwise, since the collection is finite, a small interior neighborhood of the upper corner of [0,t] would be uncovered. The excess in that section is at least

    product_j b_j^(i) − product_j t_j
         ≥ 4^(−r+1) max_j(b_j^(i)−t_j).

Thus if the section excess is ≤δ, the parameter t lies in one of K small cubes of side 4^(r−1)δ just below those endpoints. Their total parameter probability is O_r(Kδ^r). Taking δ=c_r K^(−1/r) makes at least half the sections have excess >δ. This proves the global lower bound Ω_r(K^(−1/r)), matching Euler's rounding order.

**Finite boards of shifted multiples give the same obstruction.** Use a fine grid of L^r profile labels with L≫K^(1/r). In each independent right prime bank choose a nested chain of finite unions of divisibility cylinders with masses O(1/L)-close to the L equally spaced target masses in [1/4,3/4], and with mesh bounded below by a positive multiple of 1/L. This is possible: choose only sufficiently large primes with individual cylinder probabilities arbitrarily small; their reciprocal sum diverges, so the union mass increases from 0 to 1 in arbitrarily small steps. Disjoint prime banks with divergent reciprocal sums can be formed by splitting successive blocks of primes among the finitely many banks. Use the anchor zero throughout.

For each of the L^r profiles, assign a finite disjoint group of left-bank primes so that the left event that some prime in the group divides has probability between 1/L^r and 2/L^r, using the same small-increments argument. Distinct groups are independent; for L^r≥4, the event that one specified group, and no other group, is active has probability at least a fixed positive constant times 1/L^r. On this exclusive event the right section is precisely the designated product profile. This is an actual finite rule board in Euler's class: take one modulus from each bank, with unique prime factorization and residue zero; the left group union is simply shorthand for multiple left prime cylinders assigned the same profile. The corner lower bound applies on the exclusive events, and a δ-cube meets only O_r((1+δ L)^r) grid profiles. Choosing δ=c_r K^(−1/r) and L sufficiently large proves the same lower bound in this arithmetic class. These are finite boards illustrating bracket cost, not examples with failed logarithmic density.

## One section has a different exponent

For one downset in [0,1]^r, the upward-rounded grid approximation of mesh 1/L is a union of *maximal* grid lower boxes. There is at most one maximal corner for every fixed first r−1 grid coordinates, hence O_r(L^(r−1)) boxes at excess O_r(1/L) by slicing.

This is sharp. Take the simplex D={x_i≥0, Σ x_i≤1}. A corner b of an outer box has overhang v=Σ b_i−1. Where it covers the sloped face Σ x_i=1, all the deficits b_i−x_i are nonnegative and sum to v. So corners with 0≤v<rδ each cover a face patch of normalized (r−1)-area O_r(δ^(r−1)). With K boxes, take δ=c_r K^(−1/(r−1)); those small corners cover less than half the face. At every remaining face point x covered by a box there is a corner with v≥rδ and some coordinate i with b_i−x_i≥δ. The segment x+t e_i, 0<t<δ, lies in the union and outside D. Partition these face points measurably by a choice of i. Using the first r−1 coordinates for the face, the map (x,t)→x+t e_i has volume Jacobian of absolute value 1 for each i, and overlap across the r maps costs at most r. Therefore the excess is Ω_r(δ). This proves the section lower bound, with r=1 excluded because one interval already suffices.

The two exponents answer different computational questions. Neither improves or weakens the actual density conclusion in the product-chain class, and unrestricted Erdős #25 is not resolved.
