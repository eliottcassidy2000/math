# Near-antipodal inverse winding: exact all-budget Hamilton domino counts

This builds on [the one-layer Cohn–Lempel readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796939571420399) and [the nonunit seam transfer](https://github.com/eliottcassidy2000/math/commit/71c985d8f4d8c9fb22615896cd79701a0171dc22). It counts labeled matchings in the one-flexible-layer model when the residual rotation is a q-cycle. It is not the unrestricted Lovász or Chan–Pak problem.

Let q=2h+1 be odd, u be the unit step of the residual rotation, and τ be any matching of adjacent transpositions on the physical q-cycle. A legal matching is successful when R_u τ is one cycle. Reversing the reference orientation if needed, put l=min(u^−1 mod q, q−(u^−1 mod q)). Fix j=h−l≥0. Label each physical edge by its starting site i, then give it the new address (2j+1)i mod q (or its negative if the reference orientation was reversed).

**Band complement model.** In the new addresses, select a subset S. Legality forbids pairs at cyclic difference ±(2j+1). Put A_S equal to adjacency over F_2 of the induced graph on S with differences ±1,±3,...,±(2j−1); it has no edges at j=0. Then success is exactly nonsingularity of
    I + A_S + J
over F_2, with J the all-ones matrix. Thus for every fixed j, all-budget weighted counts in q have an exact finite-state transfer and a rational generating function. At j=0 or 1, explicit formulas follow.

## Reference change and cycle-count proof

In rotation order, each physical swap is a chord of length l, and the original edge starts have rotation addresses l i (reverse orientation if necessary). Two distinct chords share an endpoint precisely at difference ±l; otherwise they cross precisely when the smaller circular separation of their starts is <l. The noncrossing differences for legal pairs are therefore ±h, ±(h−1), ..., ±(h−j+1). Since −2h=1 mod q, multiplying rotation starts by −2 sends these differences to the odd band ±1,±3,...,±(2j−1), and sends sharing to ±(2j+1). All other off-diagonal entries cross, giving I+A_S+J; the new address factor is −2l=2j+1 mod q.

For clarity, the required case of [Cohn–Lempel](https://www.sciencedirect.com/science/article/pii/0097316572900106) has a short linear proof. Scalar labels y over F_2 constant on cycles of rotation times the swaps satisfy y_(k+1)=y_τ(k) in rotation order. Hence the increments y_(k+1)+y_k vanish off endpoints, and both endpoints of a chord carry the same increment t, the sum of their two labels. Summing increments from one endpoint of a chord up to, but not including, the other sees its own t and exactly one t from each crossing chord. Thus the endpoint requirements say that the interlacement matrix kills t. Conversely each such t reconstructs y from one free starting label; the circular sum of increments vanishes because every t is repeated twice. The number of cycles is therefore 1 plus the interlacement nullity.

## Closed counts at the first two antipodal offsets

Mark each selected domino by z. At j=0, every legal pair crosses, so the matrix is I+J and is nonsingular precisely for even |S|. If L_q(z)=λ_+^q+λ_-^q for the roots of λ²=λ+z, the matching polynomial is
    H_(q,0)(z)=(L_q(z)+L_q(−z))/2.
This is the even-coefficient projection of the circular matching polynomial, obtained from its two-state adjacency transfer. In particular the unweighted count is (Lucas_q+2 cos(qπ/3))/2.

At j=1, the new word is a cyclic binary mask with positions at distance three forbidden. Its runs of ones have size at most three. A run of size two gives an (I+A_S) kernel vector (1,1) whose coordinate sum is zero, and hence makes I+A_S+J singular. For runs of length one or three, Q=I+A_S is invertible. Within either allowed run, 1^T Q^−1 1=1 in F_2 (the inverse sends 1 to the sole site or the middle site, respectively). The rank-one determinant identity says success occurs exactly when the number of runs is even.

Between successive runs, the zero gap must be ≥3, except a gap of one is allowed between two singleton runs. A gap of two is always forbidden by the distance-three rule. This is sufficient because any pair in nonconsecutive runs is at distance at least four along that route. The empty mask always works. Consequently define the two-state matrix
    g=x³/(1−x),
    T(x,z) = [[xz(x+g), xz g], [x³z³ g, x³z³ g]].
The weight of a transition chooses the current run (length 1 or 3) and the gap before the next. The exact polynomial is
    H_(q,1)(z) = 1 − (q/2)[x^q] log det(I−T(x,z)²).
Indeed trace(T^m) counts sequences of m run types and their gaps with a distinguished first run. There are q choices for its first site, while each labeled q-word is counted m times. Summing only even m gives the determinant formula. It is valid for q≥5 odd with gcd(q,3)=1, the range where l=h−1 is a unit. At z=1 it simplifies to −(q/2)[x^q] log(D_−D_+), with
    D_−=1−x−x²+x³−x⁴−x⁶+x⁸,
    D_+=1−x+x²−x³+x⁴+x⁶+x⁸.
For q=5,7,11,13,17,19,23,25 the values are 1,8,67,170,919,2224,13433,32801. At q=23, the nonzero coefficients of z^0,z²,z⁴,z⁶,z⁸,z^10 are 1,207,2714,6670,3611,230.

## Finite-state transfer for every fixed j

Nonsingularity can be counted without storing a dense matrix. Guess one global bit s and one bit x_i at each site, with x_i=0 if the site is not selected. Impose, at selected sites,
    x_i + Σ_(d=1,3,...,2j−1)(x_(i−d)+x_(i+d)) + s = 0,
and require s=Σ_i x_i and at least one x_i nonzero. These are exactly the nonzero kernel witnesses. A finite automaton on the binary mask can guess the x bits, check the bounded local windows (including the legality constraint at distance 2j+1), remember the first boundary window to close cyclically, and store the parity and nonzero flags. The guessed bit s is checked on acceptance. The same bounded-memory legality automaton can be used separately; determinize the witness automaton and take its complement within legal words. Give a selected letter weight z and use the resulting finite transition matrix to count by word length. This proves rationality for fixed j. The odd-q and coprimality conditions are periodic length filters, so they preserve rationality. Finitely many short circular lengths can be handled directly. The construction is for labeled positions, not a quotient by rotations.

## Exact replay

A direct enumeration recursively assigns the physical adjacency-edge bits, forbids adjacent ones including the wrap edge, applies each selected edge as a swap, and walks R_u τ from site zero to test return time q. At q≤25 and 0≤j≤3 with usable inverse steps it examines 866,176 matchings on 35 boards. It confirms the even-cardinality and even-run criteria at j=0 and 1 and the displayed unweighted determinant-series counts. A separate GF(2) rank replay of I+A_S+J agrees with the physical test on all 106,577 matchings across the 28 usable boards q≤21, 0≤j≤3.
