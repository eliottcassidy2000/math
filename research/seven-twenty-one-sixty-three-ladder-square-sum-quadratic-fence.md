# The 7–21–63 ladder: four readings and a quadratic square-sum fence

Write a_j=(7·3^j−1)/2 and b_j=(7·3^j+1)/2 for j≥0. The first three rungs are (3,4), (10,11), (31,32). These are pair labels as well as positive Collatz seeds. Their sums S_j=7·3^j are a third quantity, and a number of directed Hamiltonian paths is a fourth. The statements below distinguish the quantities and give exact transfers where available.

## The two signed branches and the prime-order clock

The two *unhalved algebraic* maps give a_(j+1)=3a_j+1 and b_(j+1)=3b_j−1. They are not both legal odd Collatz steps at once: the two inputs have opposite parity. The centered coordinate triples, and on the even rungs a_(2i)=(7·9^i−1)/2 gives the [earlier exact dyadic parity clock](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md). This is different from a square-sum edge and from a first-hit certificate. The actual shortcut first-drop times of the three pairs are (4,1), (1,5), (56,1).

The raw rung sums have fixed prime support; Zsigmondy acts on the **gaps**, since S_(j+d)−S_j=S_j(3^d−1). A primitive divisor of 3^d−1 has order d in the multiplicative group; for the base pair (3,1), every d≥3 gets one and d=2 is exceptional (3²−1=8). Apply [Zsigmondy's theorem](https://zenodo.org/records/2131326) at 2d to get a primitive odd prime of order 2d in 3^d+1 for d≥2. The original 7 is itself Φ₆(3)=3²−3+1, and ord₇(3)=6; the corresponding first minus-gap prime at d=3 is 13=Φ₃(3). This is the same order-test mechanism as the [7 and 53 floors in the Beal ledger](https://github.com/eliottcassidy2000/math/blob/1660e9655a0909e571841f16e0b23f2367b1e92f/research/beal-preprint-equation-number-ledger-and-six-flag-minimum.md), without implying the same prime valuations.

## Exact square-sum exclusions on the infinite ladder

Put an undirected edge between two different ladder vertices when their sum is a square.

* No lower/lower pair is an edge: a_j+a_k≡−1 mod 7.
* No mixed pair is an edge, including its own rung. For k≥j, the sum is (7·3^j/2)(1+3^(k−j)). If the gap is odd, it has exactly one factor 2. If the gap is even, 3^(k−j) is not −1 mod 7, since ord₇(3)=6 and the minus-one exponents are 3 mod 6. Thus it has exactly one factor 7. Symmetry in the expression covers either order.
* If one upper endpoint has odd rung j, then b_j≡3 mod 4 and any other upper endpoint is 0 or 3 mod 4. The sum is 3 or 2 mod 4, impossible. Hence only the endpoints b_(2i), b_(2l) can be joined.
* Among the original six vertices there is exactly one edge, **4 ↔ 32**, since 4+32=36. This is a nonadjacent rung seam, not one of the sums 7,21,63. Also any two consecutive positive integers have no common square-sum neighbor in the full graph: a common neighbor would make two positive squares differ by one.

**Quadratic separation.** For i≥4, if b_(2i) and b_(2(i+d)) are joined, then

    i+d ≥ 2 i r₀ − (r₀−1) log₃8 − log₃4,
    r₀ = floor(log_(28)(9^i/4))+1.

Consequently in the original rung indices j=2i < k=2(i+d), any such edge has k ≥ (log_(28)9) j² − O(j). Thus above a fixed finite initial region, *no edge in any fixed multiple window* j<k≤Cj can occur. The statement is stronger than ruling out consecutive rungs; it does not assert that all long edges are absent.

Proof. If s is the square root then s²=1+(7/2)(9^d+1)M, M=9^i. We have s≤2·3^(i+d), since d≥1. Also s²≡1 mod M and 3 cannot divide both s−1 and s+1, so s≥M−1. This already forces d≥i for i≥4. Let r=min(floor((i+d)/i),r₀), so r≥2, and define the rational truncation T_r=Σ_(h<r) binom(1/2,h)(7M/2)^h. Since i+d≥ri, the 3-adic square-root test yields s≡±T_r mod M^r. Here M is a power of 3 and the congruence of fractions is taken with odd-to-3 denominators. The dyadic valuations of the nonconstant terms are exactly −2h−v₂(h!), strictly decreasing, so T_r is not an integer. Its dyadic denominator D is at most 8^(r−1), and |D T_r|≤2(28 M)^(r−1)≤M^r/2 by the choice of r₀. Thus Ds differs from either representing ±D T_r by a *nonzero* integer multiple of M^r, which forces s≥M^r/(2·8^(r−1)). Combining the two estimates gives i+d≥2ir−(r−1)log₃8−log₃4. If r=floor((i+d)/i), this contradicts i+d<(r+1)i for i≥4, since (r−1)i>(r−1)log₃8+log₃4. Hence r=r₀, with the claimed bound. The resulting asymptotic follows from r₀=(log_(28)9)i+O(1).

This proof joins the [Beal repunit Laurent rounding-gap calculation](https://github.com/eliottcassidy2000/math/blob/51f5d5ab0b0eea03f53969253899fbf2754014b2/research/beal-repunit-rounding-exact-padic-permutation.md) to a dyadic integrality check: the 3-adic match restricts the representative; the dyadic denominator shows the representative cannot be the small rational truncation itself.

## What really transfers to Chan–Pak

The [Chan–Pak problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) concerns the range of the number H(T) of directed Hamiltonian paths in tournaments, with 7 and 21 the conjectured omissions. These are not the same as the square-sum Hamilton problem on [1,n]. Multiplication by 3 on the path-count side is an exact operation: append a directed triangle with every crossing arc forward. Every Hamiltonian path concatenates one in each block, and H(C₃)=3. Thus presence propagates upwards along a multiplicative 3 ladder, but absence does not propagate upwards and presence does not propagate backwards.

At 63 the distinction is visible in an explicit eight-vertex witness. On labels 0,...,7 take outgoing bit masks (234,236,57,96,235,64,4,108). For example bit j of the ith mask is 1 iff i→j. The standard subset recurrence f(S,j)=Σ f(S−{j},i), summing i→j, starts with f({j},j)=1. Its full endpoint row is (2,3,1,13,1,26,11,6), which sums to 63. Every endpoint occurs, hence the tournament is strong: in a nontrivial strong-component order, paths can end only in the last component. Appending triangles realizes every 7·3^j for j≥2. This does not prove that 7 or 21 are absent. It shows exactly where the realized tail starts if those conjectured omissions hold.

Three archive transfers: the two different prime registers in the Beal valuation ledger; the [Pell square-join](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md) distinction between an exact edge and a dynamical meeting; the [magic-square transversal lattice](https://github.com/eliottcassidy2000/math/blob/a8f5edc21f52f209be5165c9dab5d3722217ca47/research/magic-square-six-five-and-sharp-transversal-lattice.md) distinction between a local overlap and a global integral certificate. A square-sum graph on this sparse ladder does not settle the full square-sum graph or Chan–Pak.
