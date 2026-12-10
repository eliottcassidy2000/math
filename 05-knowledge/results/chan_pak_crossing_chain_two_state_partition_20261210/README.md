# Crossing-chain gains are a two-state partition function

The [crossing-chain strip formula](https://github.com/eliottcassidy2000/math/commit/082fb50389f2847825fe958c2efe2c5513dc61a8) writes the output in terms of positive coefficients indexed by which reversed arcs a path actually takes. Here is their closed form, a residue automaton polynomial in chain length, and the exact second dyadic layer.

Use k pairs a_i<b_i in a transitive order, with adjacent intervals crossing and no overlap between nonneighbors. Each interval has private gap x_i≥1; each adjacent overlap has y_i≥1. Flip all k marked pairs. For B⊂[k] let e(B) count adjacent pairs entirely in B and ∂(B) count adjacent pairs with one member in B. The coefficient for paths taking exactly the backward arcs indexed by B is

    c_B = 2^(e(B)+∂(B)).

Thus with bit b_i=1_(i∈B),

    h = Σ_B ∏_i 2^(x_i b_i) ∏_i W_i(b_i,b_(i+1)),
    W_i = [[1, 2^(y_i+1)], [2^(y_i+1), 2·3^y_i]].

The empty contribution is 1, and all paths of the original transitive tournament are preserved.

## Coefficient proof

Treat each selected backward pair (b_i,a_i) as one domino. A connector from selected domino i to selected domino j, ignoring intervening ordinary vertices, can run forward exactly when a_i<b_j. In a chain this means i≤j+1. Thus a decreasing step of the domino permutation must go down by one. Each maximal descending run is a consecutive integer interval of selected labels; such runs must be ordered increasingly as intervals, since each boundary connector is an ascent and the intervals are disjoint. Choosing which of the e(B) adjacent selected pairs are joined in the same run gives exactly 2^e(B) domino orders.

For any fixed such order, a vertex in an unselected gap has one plus the number of selected backward arcs spanning its label as its number of eligible forward slots. This is the oriented cut telescoping: add the virtual exterior slots, and the forward-crossing count minus backward-crossing count across each cut is one. Each vertex chooses independently and placements in a slot are then sorted. An endpoint of an unselected domino lies inside an active interval exactly once for the corresponding cut edge of the adjacent-index path; every other such endpoint has one slot. They contribute 2^∂(B). Ordinary gap vertices supply the stated x/y powers.

One validity issue needs the positive private gap assumption. If the two ordinary endpoints of an unselected reversed pair would occur consecutively in the old forward direction, they would have to be in the same forward slot. Its private gap has only that one available slot, since its own backward pair is unselected and no other marked interval spans the private gap. A positive number of vertices there separates the endpoints. Thus the count is not counting a vanished edge.

## A finite min-plus automaton for every modulus

Keep two residues A_0,A_1, starting from (1,2^x_1). For an overlap y and next private gap x update

    A'_0=A_0+2^(y+1) A_1,
    A'_1=2^x (2^(y+1) A_0+2·3^y A_1).

At the end the gain is A_0+A_1−1. For a fixed modulus M, every gap is either short, with its exact length g<T=max(1,v₂(M),v₃(M)), or long, with its phase in the eventual joint period of (2^g,3^g) modulo M. Charge cost one for a short choice and zero for a long choice. Dynamic programming on (A_0,A_1) modulo M with min-plus costs gives the **minimum frozen dimension** f(r) for each residue r, keeping the shared clocks automatically. It takes O(k M²(T+φ(M))²) operations, using that the joint unit period divides φ(M). It also backtracks a compatible physical chamber. By the previously proved chamber counting theorem the number of distinct gains in r up to X is Θ_{k,M}((log X)^(2k−1−f(r))) whenever there is a compatible chamber. The finite-state algorithm replaces an exponential census of simultaneously frozen gaps.

## Second dyadic layer

Fix k≥3 and q=2^a. For a nonzero residue that is not a literal power of two, the largest possible dimension is 2k−4. It is attained **exactly** at

    r=2^v η,    5≤v<a,    η∈⟨3⟩ modulo 2^(a−v),    η≠1.

Indeed a term's base-two support is its selected private gaps plus boundary overlaps. Supports of size two are the terminal singleton supports, giving only powers of two. Supports of size three are precisely an interior singleton, a terminal adjacent pair, or the whole chain if k=3. With only three frozen positions, there is at most one surviving term: the two terminal singleton supports have union of size four and no listed size-three support contains a size-two support. Interior singletons again give literal powers of two. A terminal pair and the whole three-chain both have coefficient 4; their three positive base-two gap exponents yield v≥5. Their internal overlap exponent(s) are free and yield exactly the powers of three allowed in the displayed condition. Conversely fix the three positive exponents to sum to v−2 on a terminal pair and choose a long overlap phase. All other terms vanish. Since non-pure residues cannot survive with two frozen positions, these chambers give precisely the second layer. Moduli too small to contain a listed residue simply have an empty second layer.

This is a numerical interface theorem for the physical chain, not an eventual-coverage result for Chan–Pak.
