# One physical seam compiles every dyadic Frobenius defect at linear log-height

Use the atlas's [marked triangle comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-marked-triangle-exact-local-height.md), [independent dyadic addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-phase-basis-disjoint-norm-addresses.md), and the [ordinal marked tournament compiler](https://github.com/eliottcassidy2000/math/blob/78962cda64980b7f8b895fa433f899c10bb9194d/research/marked_tournament_frobenius_digit_compiler_20261214.md). The earlier compiler prescribes an arbitrary ordinary 2-adic unit and a marked defect. Fixing the ordinary target at 1 allows a much cheaper absolute-height construction on one reversed arc.

Let A=W(F_(2^e)), e>=2, with unramified Frobenius phi. Fix a degree-e Teichmüller root ζ and C(u)=u²/phi(u). Choose D=2^q >= 2 floor((e+1)/2). For any v in 1+2A there is a coherent induced tower T_K of marked tournaments with

    vertices(T_K) = K+q+2,
    H_K = 1 + D 2^K exactly,
    C(u_K) == v modulo 2^K A,
    |sigma(u_K)| <= H_K at every complex embedding sigma.

Here u_K uses one root of unity ζ^j per Hamilton path with j in {0,...,e}. The last bound holds for the same integral lift before the 2-adic completion. The integral comparison numerator u_K²−phi(u_K), using the global cyclotomic map ζ->ζ², also has all complex absolute values <=H_K²+H_K. The ordinary log-height is K+O(log e), matching the elementary K lower scale: any positive count greater than 1 congruent to 1 mod 2^K is at least 1+2^K.

## Physical tower and compact marking rule

Use a linear spine with fixed first and last vertices, one reversed arc from last to first, and K+q internal vertices. To increase K, insert the new internal vertex just before the last. All old comparisons remain unchanged. The unique sorted path avoids the reversal and has mark zero. Paths using the reversal are indexed by the subset of internal vertices preceding the reversal; their complement goes after it, both subwords increasing. Extend old paths by placing the new vertex after the reversal (padding the subset by 0). Their marks are retained.

At precision K>=2 the new paths (new bit 1) number D2^(K−1). The q fixed reserved bits partition them into D banks of equal size 2^(K−1). Assign each bank a mark. In the final board find the highest active precision bit; its level chooses the appropriate bank table, with the same q-bit address. Where no precision bit above level one is active, use mark zero. There are D stored labels per level, not an exponential path table and not one new orientation gadget per digit.

## Digit choice in the same frame

The earlier compiler proves that C is an automorphism of principal units: on each positive graded piece the square is zero and C induces -phi, an invertible operator. This also follows directly by successive lifting. Choose u=C^(-1)(v). Use all marks zero at stage one, making u_1=1 mod 2. At K the desired additive correction after dividing by 2^(K−1) is a in F_(2^e). The e+1 vectors (1,bar ζ^j), j=0,...,e, form a binary basis because a polynomial of degree <=e vanishing both at 1 and at the degree-e element must vanish identically. Represent (0,a) in this basis. The number of selected coordinates is even and at most 2 floor((e+1)/2). Use one bank for each selected label and set the remaining even number of banks to mark zero. The extra contribution is zero at the current digit and all smaller ones. The construction uses one fixed integral frame for every reduction.

[Replay](https://github.com/eliottcassidy2000/math/blob/7464dce6ecec1e9bdc5aac011571bb2142a43d22/research/one_seam_linear_vertex_integral_frobenius_compiler_20261214.js) enumerates every reversed-arc subset over all 4,096 marked principal-unit residues at seven-digit precision for e=2. One reserved bit suffices there, so there are K+3 vertices. This provides an archimedean bound for a restricted marked comparison model. It does not prescribe arbitrary ordinary residue targets, define an absolute shtuka, or prove a Chan–Pak selector.
