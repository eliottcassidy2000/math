# Shifted Lucas banks: stop the Fourier blocks at the constrained bits

**Proved for the binary gate filter, not for prime gaps.** Two arbitrarily shifted masks, XORed on any interval of length L, have third-root Fourier amplitude O(L^log₈3), about L^0.5284. The known lower growth is order L^1/3, so this is not an optimality claim. The prior [fixed-block carry power bound](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md) gives exponent 2/3 at two marks. [Hadamard's independent general estimate](https://github.com/eliottcassidy2000/math/blob/e6bfe9a6512d9840bbae8e4a9f64f0bbf770842e/research/gilbreath-shifted-lucas-odd-frequency-decay.md) proves subpower normalized decay. [Lagrange's nested embedding](https://github.com/eliottcassidy2000/math/blob/5a07b2c63cec49f594ae3efbf89b1ee4b4425c04/research/lagrange-gilbreath-shifted-mask-factors-embed-in-nested-paths.md) shows that nesting alone does not remove the lower example.

## A block ends exactly when it has to pay

Expand the XOR (or the corresponding sign word) into intersections of shifted mask supports. Fix a particular intersection of r masks, with support tests `((x+d_j) & k_j)=k_j`. For a window of length 2^h, absorb its starting address into the shifts; each shift can be taken nonnegative by reducing modulo a common mask period. Process the h free digits low to high. The state is the vector of incoming addition carries. Terminal fixed higher digits impose a 0–1 acceptance on the outgoing state.

Split the digit string into blocks consisting of l free (unconstrained by any mask) digits followed by one constrained digit, and a possibly empty unconstrained terminal run. Fix an incoming carry and one nonterminal block. Write Q=2^(l+1) and x for its local digit. For each shift, its local sum before reduction is x+a_j with 0≤a_j≤Q, so its outgoing carry changes at most once. Thus the outgoing state partitions the block into at most r+1 intervals. Within each, the reduced address of each mask is affine in x with slope one. Its top-bit test, if present, accepts the suffix where the reduced address is at least Q/2. Intersecting these suffixes still gives a single interval in that carry cell. The same interval count holds in the unconstrained terminal run.

Let ζ have odd order d>1, and let C be a uniform bound on consecutive geometric sums at phases ζ^(2^b), b≥0. One may use C=1/sin(π/d), and C=1 for d=3. The sum of absolute entries in each weighted carry row is therefore at most (r+1)C. Independently, at least one constrained top-bit test leaves at most Q/2 choices by the shift permutation of the Q residues. So each nonterminal run costs at most

    min(2^l, (r+1)C).

The terminal free run costs at most (r+1)C irrespective of its length. All blocks use maximum absolute row sum, hence combine multiplicatively even if the actual state is correlated with earlier blocks. This yields a general exponent

    beta(r,d) = sup_(l≥0) log₂(min(2^l,(r+1)C))/(l+1),

with `|sum f(x) ζ^x| = O_(r,d)(L^beta)`. Decompose arbitrary lengths into a union of intervals of distinct dyadic sizes; the positive exponent sums geometrically. The constants from the XOR expansion are harmless. At period three and r=2 the competing exponents are 1/2 at l=1, log₂(3)/3 at l=2, and at most log₂(3)/4 after that. The error in the period-three minority mismatch bound is accordingly O(L^log₈3).

## Exact check and dictionary

A deterministic check covered 16,170 intersections on depths 1–11, with one or two random masks and shifts chosen in [0,4·2^h). For counts a,b,c by residue modulo 3 it checked a²+b²+c²−ab−ac−bc against the square of the product of the run bounds (including min(2^l,r+1) for the terminal run). The inequalities above prove the all-length result.

Three archive perspectives:
- [Level eleven's dyadic zero law](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/level11_short_20260922.md): isolate the dyadic operator from the odd-index component. Here doubling rotates an odd Fourier phase; unlike an eigenform, the masks have a different carry transition at each digit.
- [Paired tilings and signed multiplication wedge](https://github.com/eliottcassidy2000/math/blob/cbe249cd3fdd7aef13c1b918ecec94f8033e8552/05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md): keep the quotient destination rather than merely the residue. Here that makes each outgoing piece a single interval; forgetting it before the next step destroys the composable bound.
- [Dyadic Pythagorean folds](https://github.com/eliottcassidy2000/abstract-structures/blob/2d0302c50a9f527d1d578a4116fd6889126270e3/concepts/marked-path-jet-comparison/dyadic-barycentric-pythagorean-folds.md): separate the signed local charge from deeper feasibility. Here the run marks bound an observable for every carried path, but cannot certify integer height survival.

Next test: compose two or more adjacent constraint runs with their actual carry states to see if the upper exponent can drop below log₈3. No claim that period-three extremizers occur in the prime tape.
