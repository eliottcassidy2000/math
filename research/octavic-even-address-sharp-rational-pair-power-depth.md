# Exact rational reciprocal-pair power depth at even octavic addresses

2026-12-16. Combine the [even rational field classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c03c7b58e6c7599944f76f15be59fb1f2caeb32f/sources/gauss-octavic-even-rational-dyadic-splitting-units.md) with the [marked principal-unit gate](https://github.com/eliottcassidy2000/math/blob/22bc1c77360f96fa14bda40038e729f7c5efd011/research/octavic-balanced-dyadic-principal-unit-gate.md). All power assertions below are local for a *single reciprocal pair*, whose coefficient ratio may be any rational 2-adic unit (the construction in fact uses rational integers). The cross-pair ratio and global coefficient heights are not controlled.

Assume beta is rational and even in Z2. Use W+2/W=beta and X+X^(-1)=2/W−2, and let F be the named minimal marked local completion containing X,Y,W. The valuation e=4 and v(W)=v(2/W)=2 by the above classification. The identical analysis applies to Y with W and 2/W switched.

**Theorem.** For beta≠4 and m=v2(beta−4), the largest s for which X^4/r is a 2^s-th power in F for some rational unit r is:
- s=2 if beta≡2 mod 4 (m=1);
- s=m if beta≡0 mod 4 (m>=2).

If beta=4 the pair passes all powers with r=−1. Adding an odd part to the exponent does not change these existence results, since odd powers are automorphisms on principal units.

Set A=2/W, so A²=beta A−2. Expanding the marked reciprocal equation gives the exact relation
```
X^4+1 = X² (beta−4) A.
```
Thus v(X^4+1)=4m+2. Because v(r+1) is a multiple of four (or infinite), the exact best rational contact v(X^4/r−1) is 4m+2. It is attained by r=−1 and by all rational r with v2(r+1)>m. Since X^4/r always has residue 1, when testing a power we may remove the Teichmüller residue of its root.

If m=1 the best depth is 6, whereas any principal eighth power has depth at least 8 by repeated squaring; r=1 plainly works for fourth powers. If beta=4, the exact relation says X^4=−1.

For m>=2 the previous classification identifies F=Q2(zeta_8), with residue field F2. Put pi=zeta_8−1 and U_j=1+pi^j O_F. The order-eight roots of unity cover U_1/U_3: zeta_8 has depth one and its square has depth two. In checking a 2^s-th power for s>=3 we may therefore take the root in U_3. A unit in U_3 at exact depth three has squared depth six, and afterwards every square adds four. A unit in U_4 has squared depth at least eight and subsequently adds four or more. It follows that at s=m+1 the least possible power depth is 4m+6, exceeding the best rational contact. Larger s are excluded as well.

For existence at s=m, match the two leading digits before the stable depth. Let B=zeta_8−zeta_8^(-1), so B²=−2. Since (A−B)(A+B)=beta A has valuation at least ten and (A+B)−(A−B)=2B has valuation six, A≡B mod pi^4. Also X²≡1 mod pi². Writing Q=−X^4 gives
```
(Q−1)/2^m = −[(beta−4)/2^m] A X²
           = pi²+pi³ mod pi^4.
```
Indeed B=(2pi+pi²)/(1+pi) and signs are immaterial in these two digits. Let V=(1+pi³)^(2^m). The terms of binomial degrees one and two give
```
(V−1)/2^m = pi³−pi^6/2 = pi²+pi³ mod pi^4.
```
For j>=3, v(binomial(2^m,j))=4(m−v2(j)) and 3j−4v2(j)>=4, so all later terms vanish in this quotient. The last congruence uses (1+pi)^4+1=0, hence pi^4/2≡−1 mod pi². Now Q/V lies in U_(4m+4). Choose c=1 or 1+2^(m+1) to cancel its single next residual F2 digit. Then Q/(cV) lies in U_(4m+5), which is a 2^m-th power of an element of U_5. Here clearing a square shifts depth by e=4 above U_4: the map U_j to U_(j+4) is bijective for j>=5 by contraction in the equation 2z+z²=w. This proves the stated existence with r=−c (either −1 or −1−2^(m+1)). For example beta=12 supports eighth but not sixteenth powers, and beta=20 supports sixteenth but not thirty-second powers in its named completion. This is distinct from the nonrational beta=2√2 of the original local W=√2 example.

## The coefficient box even if the marked point at infinity is moved

The [box-4 cubic search](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1f15b29cf16bb8dae0d6504cc5b4f6cdf5a37b21/sources/octavic-return-cubic-optimal-mobius-coefficient-box-20261216.md) can be made projectively complete at the same box. As a primitive binary quartic, the cross-ratio-8 divisor has exactly four box-4 forms up to overall sign: the stated cubic homogenized and its images under U↦−U, U↦1/U, and their composition. There is *no* box-3 form, even if all four roots are finite. The finite-root forms at box four have coefficients (3,±4,−3,∓4,0) with positive leading term. Thus the only newly admissible charts at the optimal coefficient box are reciprocals of the old ones, not a different projective divisor presentation.

Exact replay: for degree four use the primitive candidate roots p/q with |p|<=4, 1<=q<=4; if the constant term vanishes include zero and apply the rational-root test after one factor is removed. Loop a=1..4 over leading coefficients and b,c,d,e=-4..4, evaluate at every reduced candidate by integer homogenization, retain exactly four distinct roots, and test each ordering by D(i,k)D(j,l)=8D(i,l)D(j,k), D the 2x2 determinant of root vectors. There are 32 split quartics starting at positive leading coefficient (0,4,10,18 in successive exact boxes), and the two listed hits. The infinity cases have exactly three finite roots and the same determinant test with infinity=(1,0): 74 split cubics in cumulative box four, of which (4,3,-4,-3) and (4,-3,-4,3) are the two hits. This finite enumeration is independent of the local-power theorem.

Archive analogies: [ordered Smith returns](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/05-knowledge/results/ramanujan_mixed_radix_tournament_marked_return_smith_and_fourier_20261212.md) distinguish equal first invariants by a marked next read; [the ordered quartic diamond quotient](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/01-canon/theorems/THM-3034-ordered-quartic-cross-wall-x1-14-and-diamond-quotient.md) distinguishes a sign change from a genuine deck move; [projective branch-cube replay](https://github.com/eliottcassidy2000/math/blob/4253f06c096e81ad5e33c0bc68868080498e4fc5/04-computation/six_seven_gale_cube_20261025/check_geometry.py) keeps homogeneous representatives rather than silently deleting the point at infinity. None makes the local conclusion global.

## A cross-pair obstruction: the whole four-vector never reaches eighth powers

Now suppose *all* coefficients are rational units and the same even beta is used in its minimal marked completion. Write a_i for the four marked coordinates. There is a necessary comparison that is invisible to the independent reciprocal tests:
```
(a_2 a_3)/(a_0 a_1) = 4/W^4 = lambda²,    lambda=2/W².
```
A projective Nth-power representation with rational unit coefficients would make lambda²/r an Nth power for a rational unit r, in addition to the two reciprocal-pair tests. The common projective scale cancels.

* If beta≡2 mod 4, the stronger obstruction is already a cross-pair squareclass: a_2/a_0 has squareclass −2. The local D4 field has exactly three quadratic subfields, generated by i, sqrt(5), sqrt(−5). Here Q2(W)=Q2(i), because (beta²−8)/4 is 7 mod 8, and the unramified quadratic is Q2(sqrt(5)). No odd-valuation class of Q2 becomes a square. Thus −2 divided by a rational unit cannot be a square in the named field. No even common exponent works.
* If beta≡0 mod 8, then m=v2(beta−4)=2, so the reciprocal-pair theorem excludes eighth powers already.
* If beta≡4 mod 8, then lambda+1=beta/W has valuation six and lambda−1 has valuation four. Hence v(lambda²−1)=10, and no rational unit ratio can improve that contact because its difference from 1 has valuation in 4Z. But an eighth power with residue 1 in Q2(zeta_8) has depth at least 14: strip a root of unity to U_3, then square three times (depths at least 6,10,14). This excludes eighth powers for the full chart, including beta=4 where the individual pairs admit every power.

In particular, beta=12 illustrates the loss of joint information especially cleanly: both reciprocal pairs can individually pass an eighth-power test, but the product quotient rules out the tuple. Conversely all beta≡0 mod4 admit a common square representation with coefficients 1, since sqrt(−2) belongs to their named cyclotomic field. [Euler's cross-pair computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6916271fbf0949111bb62cf7d7568f86ebaec9fe/sources/octavic-even-return-cross-pair-fourth-power-veto.md) strengthens the beta≡4 mod8 obstruction to fourth powers. The other congruence class has an exact constructive answer below.

## Complete dyadic classification with rational unit coefficients

In the named minimal completion, allowing a common projective scale and rational unit coefficient ratios, the largest permitted value of v2(N) for the *whole four-coordinate tuple* is
```
0 if beta≡2 mod4;    1 if beta≡4 mod8;    2 if beta≡0 mod8.
```
The upper bounds were proved above and by Euler. For odd parts of N use the fact that the marked coordinate ratios all have residue 1: W and A have the same leading residue since W+A=beta has valuation at least four, and X,Y reduce to 1. Raising to an odd power is an automorphism on principal units, by simple-root Hensel lifting. The common square lift for both beta≡0 mod4 classes was already given.

For a fourth power with beta≡0 mod8, only the cross-pair ratio
`C=−2Y²/(W²X²)=A²Y²/(B²X²)`
is in question: the two internal ratios are genuine fourth powers. It suffices to prove C/r is a fourth power when beta≡0,8 mod16 with the respective rational choices r=1,7. Here are exact finite initial seeds, with entries coefficients in the power basis 1,zeta_8,zeta_8²,zeta_8³. Write hats for the listed approximations.
```
beta    r     Ahat                    Xhat                      Yhat                    Z
0       1     (96,209,-392,345)       (115,-276,277,-115)       (283,52,-355,451)       (0,3,-3,1)
8       7     (-164,229,-160,-3)      (101,448,-733,589)        (-619,120,451,-757)     (0,1,0,0)
```
Put What=beta−Ahat. Direct multiplication in Z[zeta_8] gives the following normalized valuation certificates:
```
beta  v(Ahat²−beta Ahat+2)  v(Xhat²−(Ahat−2)Xhat+1)  v(Yhat²−(What−2)Yhat+1)  v(Ahat²Yhat²−r B²Xhat² Z^4)
0              19                       20                         18                       17
8              19                       16                         16                       17
```
Replay rule: multiply coefficient polynomials modulo zeta_8^4+1. Divisibility by pi=zeta_8−1 is equivalent to the sum of the four coefficients being even. To divide by pi when the sum is even, put d=−(a0+a1+a2+a3)/2 and replace the vector by (a1+a2+a3+d,a2+a3+d,a3+d,d). Iterate until the sum is odd. This certifies the table with integer operations and no floating point.

For any even rational beta with its indicated residue mod16, perturb the representative beta0 in the table by valuation at least 16. The A-polynomial residual is still of valuation at least 18, because v(Ahat)=2; its derivative has valuation 6. Hensel gives A differing from Ahat by valuation at least 12, and hence W differs from What by at least 12. The two reciprocal residuals now have valuation at least 12 and their derivatives valuation 2. Their exact roots change from the hats by at least 10. Squaring X and Y therefore changes their squares by valuation at least 14, and squaring A changes its square by at least 18. The last table entry remains of valuation at least 17; since v(B²X²)=4, this gives C/(r Z^4) in U_13. Two deep square lifts (U_5^4=U_13) finish the exact construction. Inverting either X or Y rescales C by a fourth power, and swapping W and A inverts C, so the existence statement covers every choice of marked ordering. If the same rational ratio is wanted after a swap, both r=1 and r=7 are squares in the cyclotomic quartic, hence r and r^(-1) differ by a fourth power.

This local classification does not turn the chosen coefficients into a global four-coordinate power representation. It gives exact joint unit constraints that are absent from the conductor, the valuation gap vector, and the individual reciprocal pairs.
