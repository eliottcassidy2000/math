# Hidden branches do not make new affine multipliers

The [unequal holonomy selector](slack_seminar_square_sum_unequal_holonomy_raw_subdivisions_20261209.md) gives an exact elimination test and a limitation on the square-sum routing dictionary. It is a statement about branch residue relations, independent of the subsequent existence of simple routes.

## Projection to arbitrary observed branches

Work first at one prime. Use a maximum weight forest and gauge as in the selector, retaining positive equality congruences on forest edges and unary pins after checking the other edges. Assume these internal pins are consistent. Now prescribe readings on any subset of observed branches, each to its own precision. Treat the observed readings as additional unary pins. A reading extends to all hidden branches exactly when:
1. For each observed pair, the gauged readings agree through the minimum of their two depths and the weakest edge on their forest path.
2. Each observed reading agrees with every original pin through the same bottleneck rule.
With no path there is no condition. Sufficiency is precisely the pairwise pin criterion, and CRT combines the primes. In particular after hidden variables are eliminated only unary pins and pairwise affine transports remain; no genuinely ternary branch constraint appears.

## Physically realizable two-terminal wires

Fix an even root modulus M for all the physical constraints. In the raw-histogram dictionary every edge modulus is 2Mg_e with g_e|M. This common lower bound need not hold in the support-only dictionary, so the conclusion below is for raw marks. Suppose two observed branches define a functional output relation modulo L dividing 2M², with **both** input and output reading ranging over all of Z/L. If L>1, the branch vertices must lie in one connected component. The relation is necessarily
`Y = X + c mod L` or `Y = −X + c mod L`.

Indeed by the projection test no unary pin of positive depth mod L can survive at either terminal. Prime by prime, any pair bottleneck of depth strictly below the reading depth leaves multiple outputs for a fixed input; thus the full readout at each prime is a signed affine equality. Those signs cannot vary by prime here. If the connected component has any negatively signed cycle, its affine holonomy at the common base 2M gives (2X=C) there after transport from the terminal. At any odd prime dividing L this obstructs full projection. It also obstructs when (4\mid L), because (4\mid2M) and the projected 2-adic pin has positive depth. Only L=2 remains, where + and − are indistinguishable. Thus in all nontrivial cases with distinguishable signs the connected component is sign-balanced, so the same path sign works at all primes. CRT combines the offsets.

For example, one cannot simulate the unit multiplier 3 mod 8 with genuine fixed-M square-sum signed wires and arbitrary hidden branches. General affine-unit holonomy is a useful extension of the selector, but it is not automatically an extension of this geometric dictionary.

## Why support-only marks are more expressive

Take M=30 and two parallel prescribed routes between a pair of terminals. An even route with support {0,3} has modulus 9 and gives Y=X mod 9. An odd route with support {0,5} has modulus 25 and gives Y=−X mod 25 (use representative 0). The subdivision theorem realizes both with disjoint interiors. Reading mod 15 gives Y=4X, a nontrivial mixed-CRT sign. Thus forgetting the exact histograms can genuinely enlarge the class of terminal wires; this does not create multipliers other than ±1 at any fixed prime power.
