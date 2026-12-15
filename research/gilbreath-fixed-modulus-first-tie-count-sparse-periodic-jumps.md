# Fixed-modulus Gilbreath first-tie counting without a residue diagonal

The [split-residue greedy repair](https://github.com/eliottcassidy2000/math/commit/ce2a744174517579717ad10ecb9942a741a32176) prices additional signs once the split reads are supplied. The [binary-modulus hardness proof](https://github.com/eliottcassidy2000/math/blob/7463e3dd01adf0e83f8c00e118d9cbb1566ed353/research/gilbreath_terminal_tie_residue_ambiguity_subset_sum_20261215.md) concerns counting/deciding alternatives without those reads. Here is an exact counting algorithm for the latter task whose cost depends on the **effective modulus**, not the input heights or the number of inverse branches. It extends the [aligned two-rail forward jump table](https://github.com/eliottcassidy2000/math/commit/3f5329e5c6bf7b121230ec3b66c87b1680071949) to any nonnegative integer drivers.

Let the allowed starts be a finite interval of nonnegative integers in residue r_0 mod M. Apply x↦|x−A_i| successively, with each A_i a given nonnegative integer. You may forbid all earlier zero values and prescribe the terminal tie; no intermediate split reads or signs are required. Optional given residue predicates at individual stages may use any divisor of M.

Write f for the integer multiplicity of the current height, with f(x)=0 at negative x and finite support. Store
```
D(x) = f(x)−f(x−M)
```
as a sparse signed table. Sorted prefix sums *within each residue rail* recover f at an arbitrary queried height; values can have many source histories. One initial progression interval has exactly two jumps unless it is empty. For one new driver A, let c=1 if zero is allowed, and c=2 if an early tie must be excluded. The updated weight for y≥0 is
```
g(y) = f(A+y)+f(A−y)−c f(A)[y=0].
```
For y≥M its new jump is exactly
```
D_new(y) = D(A+y)−D(A−y+M)+c f(A)[y=M].
```
The first old-jump term uses only addresses x≥A+M; the second uses only x≤A. These ranges are disjoint. So each old jump can create **at most one** new address outside the initial M-wide strip. Inside 0≤y<M use the boundary value D_new(y)=g(y). A residue predicate modulo a divisor of M is constant within each rail and simply deletes disallowed rails, without adding jumps. The sign at zero is handled once, not twice; excluding an earlier tie is a different boundary correction from allowing it.

## The effective modulus and running time

Put
```
gcd₀ = gcd(M,2A_1,…,2A_t),   m_eff=M/gcd₀.
```
After i folds every survivor's height lies in the two classes ±(r_0−Σ_(j≤i) A_j) mod gcd₀. Indeed changing the sign of any earlier driver term does not matter in this modulus because 2A_j≡0, and the next absolute value only chooses the overall sign. Thus at each fold the boundary strip contains at most 2m_eff addresses to check (at most m_eff if the two classes coincide). At most one additional address occurs at y=M. Starting with two jumps, after i steps there are at most 2+i(2m_eff+1), with the sharper M+1 increment also always available. In particular an enormous M with a large common divisor in the doubled drivers can be cheap. For aligned drivers this recovers a constant-increment two-rail picture, but no alignment is required.

Build sorted prefix sums per rail, apply the two disjoint transports and evaluate the few boundary points, then combine equal jump addresses. This takes O(t² m_eff log(2+t m_eff)) integer operations for the whole bank, with O(t m_eff) storage. Intermediate supported heights are bounded by max(last possible start, all drivers), and counts by the size of the initial interval, so the operands have polynomial bit size. For a named final tie just query f(A_t) after discarding the earlier zeros. Without a finite interval, the existence of any tie by time t bounds the start by Σ A_i, because x can decrease by at most A_i at each step. Thus that interval can be imposed for free. The exact alternative count subtracts one if the supplied reference passes the test. Bisection on the starting interval, rerunning the count, recovers an actual distinct witness in a number of calls logarithmic in the height range.

It follows that **fixed-modulus first-tie ambiguity and counting are polynomial-time on arbitrary driver tapes**, with no intermediate residues supplied; the binary-encoded variable-modulus hardness is consistent with the m_eff dependence. This does not minimize a combined sign-and-residue certificate. Nor does it find the first tie at a new prime. It counts and finds witnesses conditional on the drivers and named tie. A replay checked 17672 random update stages against literal enumeration, including earlier ties allowed or forbidden, and the effective-modulus storage bound.

## Transfer tests

The proof works because the two pullbacks of the discrete derivative use disjoint slabs: transporting an existing jump never copies it. New information is created only at a controlled boundary. The recently sharpened [exact right-edge defect reflection](https://github.com/eliottcassidy2000/math/blob/d5f2a6c1f9cd05b895320c3d6ebf739bd03b6907/research/gilbreath_double_inner_color_edge_excess_reflection_20261215.md) distinguishes attainable defects from their weighted lower bounds; it is a different recurrence, so its attainable-set periodicity is not inferred from this forward count. Likewise the [Project 11 joint kernel](https://github.com/eliottcassidy2000/absolute-shtuka/blob/267abc82b0e917991192c39cc3275e76890af975/sources/project11-joint-pivot-and-certificate-coefficient-system.md) only has this same-frame compression if one actually proves disjoint transport and bounded boundary for its named coefficient supports.

## A smaller residue bank when the drivers nearly align

Maintaining an explicit set R_i of *formal* residues also avoids enumerating the effective modulus when it is large: start with {r_0}, and update by R_i={±(r−A_i) mod M : r in R_(i−1)}, intersecting any reported residue predicate. Branch legality is ignored in R_i, so it is only a superset of reached residues, but only its heights in [0,M) need the boundary calculation. Outside the strip, the same disjoint jump transport applies unchanged. Total support after t steps is bounded by 2 + Σ_(i≤t)(|R_i|+1).

Write g=gcd₀ and let η_i be the centered representative of (2A_i mod M)/g modulo M/g; equivalently η_i is 2A_i/g reduced into a centered interval, and only the numerator's *residue* must be divisible by g, not A_i. Expanding the recurrence shows that each residue after i lies in one of two translates (accounting for ±r_0) of the subset sums of gη_1,…,gη_i. Hence |R_i|≤2 min(M/g,1+Σ_(j≤i)|η_j|) even without any intermediate reads. This includes banks of exponentially large binary moduli whose drivers have uniformly small centered doubled defects. It does not cover the general variable-modulus hardness construction, which can have exponentially large centered defects. Thus the dependence is on a concrete near-alignment parameter, not the numerical height of the drivers or all M listed residues.
