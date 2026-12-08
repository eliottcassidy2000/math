# A Ferrers rule for ternary loss, and a two-axis Zeckendorf carry

This extends the [elliptic Singer/ternary tower](../elliptic_singer_trefoil_collatz_tower_20261208/README.md), the [Zeckendorf color cursor and shared ropes](https://github.com/eliottcassidy2000/math/commit/6aa4bb2f223cb0ee503c9f5b4acbf374b7e6e8fc), the [56-slot Moore stripe analysis](https://github.com/eliottcassidy2000/math/commit/20f41e740373d66158a9cfeb8c616c115b5105cd), the [four-packet Collatz carry](https://github.com/eliottcassidy2000/math/commit/fbbd488fa00c64178afd550876b7a2ff4879e4e1), the [61/63/65 marked flanks](https://github.com/eliottcassidy2000/math/commit/f04aade881e17f46204ff07b754ff5ac4a1e6bed), and the [early Zeckendorf seam tables](https://github.com/eliottcassidy2000/math/commit/3f7707885374c5317349ee27045e3970c3856dee). The old Ferrers coloring and a legal Fibonacci word are two separate readings. The Ferrers boards below measure lost digits or missing heights rather than replacing the A/B/C color cursor.

## 1. Ferrers kernel strips, not just a multiplicity slogan

For A=C_(3^a)×C_(3^b), a≥b≥0, draw two rows of lengths a,b. The first k columns have min(k,a)+min(k,b) cells. For each y in the image of [3]^k, its fibre has exactly

    3^(min(k,a)+min(k,b))

points, by counting the kernel separately on the two axes. Thus the height of the next column is the logarithm base three of the new preimage factor (for landings in the new image). Initially there are nine choices per layer; after the shorter row ends there are three; after both rows end there is no new loss. One-axis Collatz modulo 7·3^s has the board (s,0), after shifting x+1 to make the odd branch multiplication by 3/2 on this coordinate. The mod-7 rail still permutes. On the nonsinger elliptic branch, full 3-primary torsion has board (s,s) with s=v₃(q−1), and it loses both rows together. This is an exact inverse-fibre statement for a fixed affine word, not an integer asymptotic Collatz claim.

## 2. Fibonacci addresses can refill both rows, with the parity guard made explicit

Use the recurrence matrix A=[[1,1],[1,0]]. Two consecutive Fibonacci readings are a two-coordinate address, so rather than adding their values and forgetting the pair, keep the recurrence. Its eighth power is

    A⁸ = [[34,21],[21,13]] = I+3B,  B=[[11,7],[7,4]].

For any pair v not zero modulo 3, v and Bv are linearly independent modulo 3: B mod3 has characteristic polynomial X²+1, irreducible over F3. The first direction is a scalar dilation, the second an eight-step Fibonacci return. More precisely, for s≥1,

    (i,j) ↦ 13^i (A⁸)^j v (mod 3^s),    0≤i,j<3^(s−1),

is a bijection onto all pairs lifting v mod3. Proof: for any integer matrix U=I+3D, U^(3^t)≡I+3^(t+1)D mod3^(t+2), by inductive binomial expansion. After the lowest s digits are set, the two new exponent digits therefore add independent increments along v and Bv modulo the next power, since (13−1)/3≡1. Induction gives uniqueness and existence. Pure Fibonacci return preserves the indefinite quadratic norm x²−xy−y², whereas the scalar raises it by 13². The Fibonacci generator selects the phase inside a fixed norm fibre and the scalar selects the norm; the determinant of these two directions is a unit on every primitive address.

There is a literal parity obstruction for two **odd** coordinates. Modulo 2 the Fibonacci matrix has order three and cycles the three nonzero pairs. Thus A⁸ can return an odd-odd pair to odd-odd only every third use; that makes the first ternary phase digit inaccessible. A simple change in the evolution fixes it:

    M = 2A⁸−I = [[67,42],[42,25]] = I+6B.

M is positive, is I mod2, and its infinitesimal direction is 2B, still independent of the scalar direction. Hence the same theorem holds with M instead of A⁸, now preserving both parities at every step. M is not a mere Fibonacci index shift; it multiplies x²−xy−y² by −89 rather than preserving it. This is a way to refill two rows rather than simply reverse their erasure. For classical Zeckendorf background see [Koloğlu et al.](https://www.fq.math.ca/Papers1/49-2/KologluKoppMillerWang.pdf). We use its Fibonacci recurrence, not a claim that ordinary Zeckendorf digit deletion is multiplication by three.

## 3. The tripling boundary is itself a board

Write any positive odd N uniquely as u·3^j with gcd(u,6)=1. Ordered join with a directed triangle multiplies H by 3. Hence on each unit rail the attainable counts are an upper ray, starting at some level m(u), or absent throughout if m(u)=∞. Missing heights are an initial column of length m(u). The columns are not assumed monotone in the unit u; this is a Ferrers-style prefix property, not a partition with columns already sorted. Join multiplication also gives m(uv)≤m(u)+m(v) when both right-hand levels are finite.

The known missing 7 and 21 and the exact witness at 63 therefore give **m(7)=2**. The 61 and 65 witnesses give m(61)=m(65)=0, not shorter moves on the same 7 rail. Their Zeckendorf readings are

    21 = F₈,
    61 = F₁₀+F₅+F₂,
    63 = F₁₀+F₆,
    65 = F₁₀+F₆+F₃.

The ±2 operation can either re-pack a wing (63→61) or append a legal Fibonacci piece (63→65). Tripling moves vertically on a fixed unit rail; it does not act as that edit on a Fibonacci decomposition. The archived 63→61 single-arc switch is replayed. The 65 witness is the ordinary backward seam on a transitive six-vertex core. This reframes Chan–Pak as showing every other unit column has height zero; the board description does not establish that.

## 4. Why a simple modular blow-up cannot be the physical two-axis carry

Suppose a fixed one-hole tournament substitution uses the input tournament as a homogeneous module, and genuinely supports two separate visits to that module in a single Hamiltonian path. Test on a growing transitive input TT_n. There is a quotient run pattern with two nonempty visits to the module. A two-cover can use that pattern in one slot and a third nonempty visit alone in the second. Assign the n internal vertices surjectively to these three runs; each run is forced to be increasing. Thus the new Q is at least 3^n−3·2^n+3. The input pair is only (1,2^n). Consequently no such construction acts by a fixed linear two-by-two matrix on (H,Q) for all sources. This holds for arbitrary fixed outside contacts uniform to the module, not just the four-card examples. A context that never visits twice has no new 2^n term in H on this test, so it cannot realize M either.

This isolates a physically meaningful next target: a core-changing operation, or a reader with a richer cover profile, that emulates the two ternary directions while controlling absolute height. The positive parity-preserving matrix solves the modular arithmetic part, not the tournament realization or the absolute selector.

Run replay.js for the two-axis digit round trips, Ferrers kernel strips, and marked 61-to-63 controls.
