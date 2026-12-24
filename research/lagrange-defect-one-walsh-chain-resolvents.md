# Resolvents for all three connected defect-one chain cores

This answers the chain summation in the [first-order Walsh defect expansion](https://github.com/eliottcassidy2000/each-problem/commit/e9bc0cf4c62a61bc44194bc677b478e51f03109c). There is a finite half-edge state sum on the three suppressed cores. Each chain has two explicit resolvent transfers, according to whether it contains a cut (a join of two original path endpoints). The distinction prevents a false contribution from original runs that would close up.

Let X=zA/n. For a chain oriented from its first core endpoint to its second, assign to each endpoint a parity a,b∈{0,1} and a direction sign σ,τ∈{+1,−1}. The parity is the distance modulo two from the endpoint of the corresponding original run; it agrees at the two ends of each even run. A direction sign + means traversal agrees with the chosen chain direction. Put
```
P₀(X)=X²(I−X²)⁻¹,
P₁(X)=X(I−X²)⁻¹.
```
Use the following two matrix-entry transfers:
```
uncut:  1[σ=τ] P_(a xor b)(σX),
cut:   −P_a(σX)(I−X²)(I+X²)⁻¹ P_b(τX).
```
In both cases the entry is indexed by the two named physical images of the chain ends. Loop entries are diagonal.

## Deriving the cut transfer

At a degree-two vertex of the quotient, the two incidences either belong to one original internal-path vertex (continue), or to two distinct run endpoints (cut). A cut gives partition Möbius weight −1. For k≥1 cuts along one chain, the first and last segments have prescribed positive-length parities a,b. Every intervening complete run has positive even length, and its two allowed directions coincide in sign, contributing 2P₀(X). Thus the sum over k is −P_a(σX)(I+2P₀(X))⁻¹P_b(τX); substituting P₀ yields the stated transfer. With no cuts the orientation sign must be constant and the chain length parity is a xor b. Edge signs on reversed segments are precisely accounted for by evaluating the relevant power at −X.

## Finite branch assembly

Take the figure eight, theta, and dumbbell, with any fixed reference direction for each chain. For each branch vertex, partially match its incident half-edges in pairs:
* paired half-edges represent one internal original-path vertex, so they have equal parity and opposite inward/outward status at the branch;
* unpaired half-edges are original run endpoints, so have parity zero;
* if the branch degree is d and there are p matched pairs, the quotient partition block has d−p original vertices, so multiply by (−1)^(d−p−1)(d−p−1)!.

Inward status is read from the sign and whether the half-edge is the first or last end of its reference chain. For every edge choose cut or uncut. Reject a state if paired half-edges and uncut chains already form a closed component: such a component has no surviving run endpoint. This is the only global exclusion. Cut chains have terminating segments at both branch interfaces, and any segments between their cuts are already complete paths.

Sum the product of all chain entries and branch weights over these states and over all physical images of branch vertices. Divide by 8,12,8 for the three skeletons, respectively (including the independent loop flips, parallel-chain permutations, and any exchange of branch sites). Multiply by n: the matrix-entry weight has denominator n^m, whereas defect one uses n^(m−1). This gives C₁(A;z) exactly coefficient by coefficient.

To see the combinatorial factor, retain the oriented original runs before identifying their vertices. The chosen pairing and cuts determine precisely their incidences, and the retained signs give their two directed orientations for each complete even run. Conversely these data reconstruct the original partition and runs up to the action of the suppressed skeleton. Labelling the runs gives the original c! factor, canceled by the exponential normalization. The orientation-sensitive division over skeleton automorphisms counts each decorated orbit with its correct weight. No extra factor is inserted for an interior complete run: its two directions were already summed in 2P₀.

The resolvents converge in operator norm whenever |z|·||A/n||<1. Thus this **formal first-order connected correction itself** can be evaluated at z=1 on regular families with a uniform norm gap. This does not show that the order-N⁻² remainder of the coefficientwise expansion is uniform when summed over all Walsh degrees. The [permanent-minor obstacle](https://github.com/eliottcassidy2000/each-problem/commit/c27daa4ac29f1cb7a5525979e1cb5b07e1ea5d97) remains a separate analytic step.
