# One unmarked cubic moment usually reads every lex tournament; exact 3-divisibility alias law and one marked coefficient repair
23 Dec 2026. Extends Euclid's [two-moment decoder](https://github.com/eliottcassidy2000/math/commit/e157ce4c4af0811dbfdaeff506b39623eca6de4b) and [2-adic three-type precision](https://github.com/eliottcassidy2000/math/commit/e1274aa6ddcc7a2575c67dcf3f5f94eb9c1cec9a). Different from a generic A000568 formula.

## Unmarked raw cubic: exactly which size levels collide

Take the four size-4 tournament types in order transitive, chiral source, chiral sink, strong. Their doubled centered degree distributions have variances v=(5,3,3,1) and third moments 6c with c=(0,1,−1,0). In a lex word of R factors (inner index j=0,...,R−1), a uniform random vertex has doubled centered degree sum of independent 4^j times the factor variables. N=4^R, its ordinary mean doubled degree is N−1. So the raw cubic moment, after removing the common (N−1)^3 and dividing by 3, is

    M = (4^R−1) sum_j v_j 16^j + 2 sum_j c_j 64^j.

**Theorem.** This one unmarked scalar is injective on all 4^R words iff R is not divisible by 3, or R=3 (also R=0 trivial). Every multiple R=3m>=6 has collisions.

Proof. For two words let a_j=(v_j−v'_j)/2 and b_j=c_j−c'_j. Possible pairs are exactly (0,0), (±1,±1), (±2,0), (0,±2). Put A=sum a_j16^j, B=sum b_j64^j, L=4^R−1. Equality of raw cubics iff LA=−B.

If gcd(R,3)=1, reduction modulo L permutes the exponents 3j mod R, so B is congruent to C=sum b_j4^(3j mod R). Its absolute value <=2(4^R−1)/3<L. Thus C=0; a largest nonzero base-four digit of absolute value >=1 cannot be canceled by all smaller digits (sum <=2/3 of its unit). Hence all b_j=0, B=0, A=0, also all a_j=0 by the analogous base16 argument. The original words agree.

If R=3m, reduction modulo L groups each triple (i,i+m,i+2m), i=0,...,m−1. The resulting sum has digits b_i+b_(i+m)+b_(i+2m) in base64, each absolute value <=6 and total magnitude <=6L/63<L. By leading-digit dominance, equal moments require every triple sum zero. Conversely with these zero sums, division by L gives the exact equality condition
    A = sum_(i=0)^(m−1) b_i 64^i − 4^R sum_(i=0)^(m−1) b_(i+2m)64^i.
This is an exact collision compiler (all signed integer digits, not modular heuristic). Coefficientwise equality follows too: left has base4 digits only at even exponents, right only at multiples of 3. At an overlap exponent divisible by 6 the difference could be ±4 (other nonzero multiples of 4 impossible), but the next exponent has no digit from either side, so such a carry cannot propagate and is forbidden. At nonoverlap exponents the digit is bounded by 2. Starting at exponent zero, induction gives equality of all physical digits. Equivalently enforce a_j=0 unless j divisible3; b_i=0 for i odd and a_(3i/2)=b_i otherwise; b_(i+2m)=0 when m+i odd and a_((R+3i)/2)=−b_(i+2m) otherwise; plus the triple-sum conditions. All these conditions are necessary and sufficient.

For m=1, b2=0, a0=b0, a1=a2=0 and b1=−b0. The allowed pairs then force b0=b1=0 (a0=b0 permits only 0,±1; a1=0 permits b1 only 0,±2). Thus R=3 is injective.

For every m>=2 construct a transitive/strong swap at j=3m−3 with a_j=−2 and b_j=0. Also place opposite chiral swaps with b_(2m−2)=−2, b_(3m−2)=+2 and a=0. These three positions are distinct; use identical filler factors elsewhere. Then A=−2*16^(3m−3), B=−2*64^(2m−2)+2*64^(3m−2)=−LA. This proves actual collisions for every listed level. QED.

Exact integer census through R=9 produced distinct raw cubic counts
    4,16,64,256,1024,4032,16384,65536,254016.
The first collision is at R=6, not R=3, and the resonance recurs exactly when 3 divides R. This is a literal 3->4 radix interaction, not an unproved analogy. The separate centered moment is still useful at the resonant depths.

## One marked coefficient restores all four types at two bits per rung

Fix an even-order inner tournament U with named vertex u, and a representative of each four-vertex outer type with root chosen at outdegree d=0,1,2,3 respectively: chiral sink, transitive degree-one vertex, strong degree-two vertex, chiral source. Let n=|U|, t=v2(n)−1. At each lex product retain the corresponding marked vertex. Write D and W for marked outdegree and marked number of length-two directed walks. In outer type let d and w be the analogous quantities. The exact recursion by counting intermediate vertices is
    D'=D+n d,
    W'=W+n d D + d n(n−1)/2 + n² w
       =W+(n/2)d(2D+n−1)+n² w.
The coefficient of d is of valuation v2(n)−1 because n is even, and n² term has higher valuation than even a difference of two degrees. If two words first differ at inner index j, the exact valuation of the walk-count difference is
    v2(W_final−W'_final)=t+2j+v2(d_j−d'_j)
                        =t+2j+[same parity].
All later increments have valuation >=t+2j+2, so cannot erase the distinction. Therefore (W_final−W_base)/2^t mod 4^R is a bijection of the four-type words to ALL residues, not just the three-type characteristic-polynomial quotient. This uses the chosen local root and does not recover unmarked labels by itself. The root's outdegree also has the obvious positional mixed-radix read; the length-two count adds the exact *higher walk* preservation and counts genuine directed paths of length two (no repeated vertex possible in a tournament).

The relation to Euclid's integral coronal theorem is exact. Put ell=e_u^T adj(xI−A)1, p=det(xI−A), q=1^T adj(xI−A)1. Rank-one resolvent gives
    ell'=ell q^3 ell_T(p/q).
Here ell_T=x³+d x²+w x+(walk3−a); for d=0,1,2,3 the explicit representatives give l=x³−1, x³+x², x³+2x²+3x+1, x³+3x²+3x+2. The coefficient of x^(n−3) in ell is W because the first two nonleading coefficients of a tournament characteristic polynomial vanish. Thus a single coefficient reads the whole marked four-letter address even where the unmarked binary Jordan structure freezes.

For arbitrary fixed chiral suffix with q valuation s>=1 (not necessarily q's top coefficient), an even stronger full marked polynomial law is obtained. Euclid proved q's valuation increases by2, p differences after first type divergence of valuation >=3(s+2j), and these never decrease. At the first marked divergence, ell' factors differ in leading term (d−d')p²q. Odd difference gives valuation s+2j. Even difference gives s+2j+1; the only tie at s+2j=1 reduces to p r(p+r) or p²r, r=q/2 mod2, nonzero and same leading degree because deg r<deg p. Later factors differ at higher valuation. This yields the same exact ultrametric with s instead of t. Moreover the highest-degree coefficient in the first-difference reduction is at final degree ell minus (deg p−deg(q/2^s mod2)). This degree deficit stays constant as normalized q's leading reduction is p³r (at s=1 it is p²r(p+r)). Hence one fixed coefficient has all the distinguishing valuations, for every word and every rung. Exactly 2R adaptive or fixed bit positions after removing the common lower residue, achieving the information lower bound. The first chiral block of size4 has s=t=1, deficit2 and this coefficient is W.

Replays: 2142 unordered full marked polynomial pairs through R=3, exact mod2^20 recursion. Scalar walk counts bijective on all 4^R words through R=6; 34,782 pairwise valuations through R=4. Raw cubic census exact through R=9. All proofs independent of finite experimentation.

Three archive roots:
* [64 tilings/8×8 integral gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): binary rank collapse retains weighted higher digits, now a single two-bit-per-rung coefficient.
* [Joint named displacement receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md): preserve a directed named comparison, not merely rank. Here the unmarked collision is repaired by the actual rooted walk register.
* [Binary sign common-frame rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-sign-kernel-common-frame-rank.md): integral signs can survive the binary quotient; the chiral pairs are separated by the retained higher information. No global absolute-shtuka construction or general tournament count asserted.
