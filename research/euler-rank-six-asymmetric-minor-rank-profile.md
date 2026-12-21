# A passing asymmetric corner has a forced minor-rank imbalance

Use the [two null partners and border criterion](lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md). For a hypothetical passing rank-six corner write k(v) for the input null and l(v) for the left null, both permutations extended by zero. Fix any nonzero input covector a and output vector b. Let N(a,b) be the number of rank-five slices remaining after restricting to ker a on the input and projecting modulo <b> on the output (the result is a 5×5 pencil).

Then N(a,b) is always even. For every nonzero a there is a nonzero b with **N(a,b)≤12 or N(a,b)≥20**; the same holds with the roles reversed. In particular a near-uniform rank-five count of 14,16,18 for all marks of one shore is impossible. These are unrestricted necessary conditions, not a construction.

## Reduction to a Walsh row

A restricted/projected slice is invertible exactly when a(k(v))=l(v)(b)=1. If the first bit is 1 the input restriction is an isomorphism onto the full five-dimensional image; projecting preserves rank five iff the second bit is 1. If the first bit is 0, the projection cannot restore missing rank. Thus N is the number of joint ones in two balanced bits on all 64 parameters. The adjugate has entries of Boolean degree at most 5, and equals k(v)l(v) including at v=0, so summing the joint bits yields zero mod 2. Therefore
```
W(a,b) = Σ_v (−1)^(a(k(v))+l(v)(b)) = 4N(a,b)−64
```
is divisible by 8. In coordinates l(v), for fixed a this is precisely one Walsh transform of a balanced function. The zero column vanishes and Parseval gives Σ_b W(a,b)^2=4096. If all 63 nonzero columns were between −8 and 8, their squares would sum to at most 4032, a contradiction. Some absolute value is at least 16, proving the dichotomy. Swapping the null lists proves the other shore statement.

## The full rank distribution is determined by one further bit test

On 63 nonzero slices let E(a,b) count parameters for which both bits are zero and b lies in the image of the restricted map B(v)|ker a. For this named minor the exact profile is:
```
rank 5:  N
rank 4:  63−N−E
rank 3:  E.
```
Both bits zero identifies exactly N−1 nonzero addresses, so 0≤E≤N−1. Indeed, a zero first bit makes the image of the restriction four-dimensional; projection then loses one more rank exactly when b belongs to it. A one first bit and zero second bit loses one rank from the otherwise full five-dimensional image. This isolates the only extra incidence bit not determined by the null matchings. It supplies a small invariant/test for a direct asymmetric pencil search after choosing both deletion marks, rather than imposing any forbidden symmetry.
