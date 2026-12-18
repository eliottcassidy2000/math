# Two exact moments: sharp fixed banks of exact and modular prefix cuts

Keep a realizable strict absolute-difference sign tape, the pinned end gaps and span, and the first two exact power sums of the cumulative offsets. Let the n=w−3 free offsets be z_1<...<z_n. Write a_i for the integer coefficient of z_i in the apex on this tape. Fix an output modulus Q≥2. Each internal cut i, between z_i and z_(i+1), may be unread, read as a prefix sum modulo Q, or read as an exact integer prefix sum. “Critical” means a_i−a_(i+1) is nonzero modulo Q.

**The fixed bank suffices if and only if** at least one of these holds:

1. Every critical cut is read, at least modulo Q.
2. At most one of the n−1 internal cuts is not read exactly.

This is universal over integer templates in the prescribed chamber; the pins are supplied but may differ between instances. The conclusion is for fixed banks. With k critical cuts and n≥3, the minimum residue-only budget is k, and the minimum exact-only budget is min(k,n−2). In particular, the second exact moment saves just one exact prefix read when *every* cut is critical, and none otherwise. If n≤2, the two moments suffice with no reads. This is different from reading individually named slots.

## Why those conditions suffice

After subtracting the pins, the first moment supplies the total free-offset sum. By summation by parts, it and the critical prefix sums modulo Q determine the apex modulo Q. Alternatively, knowing all but one cut exactly leaves only two adjacent offsets not individually fixed. Their sum and square sum are obtained by subtraction from the two moments, and their order recovers them from those two numbers. With no omitted cut all coordinates are already fixed.

## Why no other fixed bank works

This uses the arithmetic tangent-to-chamber move of the [two-exact-moment named-slot theorem](https://github.com/eliottcassidy2000/math/blob/bec758d8fc6e686398320ff2f1644ea7660f9fc0/research/littlewood-gilbreath-exact-two-moments-sharp-named-residue-repair.md), but with adjacent transfers rather than free-coordinate moves. Let i be a critical unread cut and j any other cut not read exactly. Write v_i=e_i−e_(i+1), and similarly for j. These basis vectors change precisely their own prefix sum by one and preserve the total. Take a real template h in the strict chamber, including the pinned coordinates. Both v_i·h and v_j·h are strictly negative.

Choose a large prime P not dividing Q, and set δ=P v_i+B v_j. Choose B a multiple of Q within O(Q) of −P(v_i·h)/(v_j·h), avoiding multiples of P. Along these choices, δ/P tends to a nonzero vector perpendicular to h. Hence δ·x=0 meets the open chamber for sufficiently large P: a small real move in the limiting normal direction first reaches the plane, and a rational point exists in that open portion of the rational plane. Scale the rational point to an integer template h' interior to the same chamber with δ·h'=0. This construction never requires changing an already specified numerical pin on just one board; the two boards use the pins of their common scaled point.

The free coordinates of δ have gcd 1. Indeed the integral adjacent-transfer basis is unimodular on the lattice of vectors of sum zero (its inverse is prefix summation), and gcd(P,B)=1. Also Σδ_i² is even since Σδ_i=0. Therefore an integer free vector u can be chosen with δ·u=−Σδ_i²/2. Compare T h'+u and T h'+u+δ, using u=0 off the free positions and sufficiently large integer T. Both lie in the original strict chamber by openness and homogeneity. They share every pin and the exact first and second moments; the second-moment difference is 2δ·(T h'+u)+Σδ_i²=0.

All originally exact prefix reads are unchanged. If cut j was read modulo Q, its change B disappears modulo Q. Every other read (except the unread cut i) is unchanged. But the target changes by P(a_i−a_(i+1)) modulo Q, which is nonzero. This proves the fixed-bank obstruction.

## Examples and scope

At width 15 on the all-positive tape, the [single-moment dyadic cut law](https://github.com/eliottcassidy2000/math/blob/2740869ed302e3f80dadca6478485fa51a6f2b51/research/gilbreath-width-seven-moment-gap-and-lucas-parity-cutoff.md) gives 0,1,3,5,11 additional reads at moduli 2,4,8,16,32. The second exact moment changes only the last number and only with exact prefix reads: it becomes 10. Similarly [width 25's ternary tape](https://github.com/eliottcassidy2000/math/blob/8476c0ed728287a3e60bf852ea59670f88542225/research/riemann-gilbreath-prefix-cut-prime-power-carry-spectrum.md) drops from 21 to 20 exact reads modulo 3 and remains at 21 residue reads. The separator is whether the bank freezes all but one transfer direction *integrally*, not whether its modular rank happens to be maximal.

No adaptive lower bound with the second moment, prescribed numeric pin triple, or actual consecutive-prime realization is asserted here.
