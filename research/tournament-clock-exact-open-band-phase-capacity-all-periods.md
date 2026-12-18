# Exact open-band phase capacity for every material period

Take positive masses of **least** material period p≥3 in x_(j+1)=(2−λm_j)x_j−x_(j−1), λ>0. Let q≥2 be the finite projective order of an open-band monodromy, with the Dirichlet start x₀=0. The maximum number of material phases that have a zero somewhere is
```
p    if q≥3 and p,q are not both even;
p−1  if q=2 or if p and q are both even.
```
An observed phase has one zero in every pq sites. The result classifies capacity for positive real algebraic profiles, not rational realizability. It combines the existing [order-two phase capacity](./erdos-tournament-clock-denominator-two-sharp-phase-capacity.md), [small three-phase cases](./littlewood-tournament-clock-three-phases-denominator-three-and-four.md), and [all-order three-phase motif](./tournament-clock-period-three-all-orders-two-five-motif.md) with a general angle parametrization and a sharp one-missed-phase construction.

## The exact inverse angle register

Choose the complex Floquet solution z_j=r_j exp(iφ_j) with positive oriented Wronskian 1 and z₀ positive real; its imaginary part is proportional to the Dirichlet wave. Define α_j∈(0,π) as the positive increments of the arguments. The Floquet relation at an open-band mode has unit-modulus multiplier, so the α_j and r_j are periodic and
```
 r_j r_(j+1) sin α_j = 1,
 c_j = 2−λm_j = (cot α_(j−1)+cot α_j)/r_j².
```
Conversely these equations give a real recurrence and exactly that Floquet solution: the imaginary parts of (z_(j+1)+z_(j−1))/z_j cancel by the equal Wronskians. To solve for the amplitudes, add `log r_j+log r_(j+1)=-log sin α_j` around the period with alternating signs. At odd p the solution is unique; at even p it exists exactly when the sine products on the two index parities agree, and then there is one reciprocal shore scaling parameter. Positive masses require c_j<2.

Because the total Θ=Σα_j has exact denominator q in units of π, a material phase is observed iff its cumulative angle is a multiple of π/q modulo π. If all phases are observed, every increment must have form πk_j/q, 1≤k_j≤q−1, with gcd(Σk_j,q)=1. Its exact zero in phase j has period number t with
```
 t ≡ −(Σ_(h<j) k_h)(Σ_h k_h)^(-1) mod q.
```
This provides the physical zero schedule, not just the count.

## Full visibility and parity obstruction

For even p and even q, take ζ=exp(iπ/q) in the equality of alternating sine products. After canceling the common powers of 2i, apply the cyclotomic automorphism ζ→−ζ (q+1 is coprime to 2q). It multiplies each factor ζ^k−ζ^(−k) by (−1)^k. Both products are nonzero, so the two parity classes have equal sums mod 2, and Σk_j is even. This contradicts projective order q. At q=2 all k_j=1, all cotangents vanish, and full visibility forces the constant coefficient word, contrary to least period p≥3.

For the allowed full-visibility cases let θ=π/q. Take one contiguous run of k_j=1 and one of k_j=q−1. For odd p use (p−1)/2 occurrences of 1; for even p use (p−2)/2 (and q is then odd). The total increment integer is −1 or −2 modulo q respectively. All sines agree, so all amplitudes equal 1/√sin θ. Interior coefficients are ±2cos θ and the two transition coefficients are zero; all are less than 2. The two distinct runs have least period p. A smaller coefficient period would force a smaller increment period as well: its transfer commutes with the non-scalar open-band p-transfer, acts on the same complex Floquet eigenline, and multiplies z by a constant unit factor. This leaves the increment sequence invariant, which here is impossible.

## One missed phase in every forbidden case

For even p and even q (including q=2), take a consecutive pair of increments both θ/2, and all other increments θ or π−θ. Among the latter take (p−4)/2 positives θ and p/2 negatives π−θ, with a negative at each end adjacent to the small pair. The increment sum in units of θ is −1 modulo q, so the order is exact. The only cumulative angle off the q-grid is the vertex **between** the two half increments. Set all radii to 1/√sin θ except at that vertex, where take √sin θ/sin(θ/2). This satisfies all adjacent Wronskian products. The coefficient at that missed vertex and at each of its two neighbors is exactly 1 (use sin θ cot(θ/2)=1+cos θ); all other coefficients are 0 or ±2cos θ. Hence all masses are positive. The unique adjacent low-angle pair forces least period p by the same Floquet argument.

For odd p and q=2, take all increments π/2 except a consecutive pair α,π−α with α near but unequal to π/2. The total is pπ/2 and hence has order 2. Only the intermediate vertex leaves the grid. Set all radii to 1 except there, with radius 1/sin α. Its coefficient is zero, and its neighbors have coefficients ±cot α, each less than 2 for α chosen sufficiently near π/2. The two special increments again force least period p. Rotating the construction places the missed phase anywhere except the designated zero anchor.

These constructions give exactly the declared phase sets by the argument-grid test. They do not claim any result on all phases simultaneously at a hyperbolic pole or on prime realization of the coefficients.
