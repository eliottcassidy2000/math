# Clean-wheel collars: nonzero versus unit labels

Use the wheel map
`T_s(c,g,a)=(c+1,g+s(c+1),a+g+s(c+1))`, with `s=±1`.
The *unit* rule requires gcd(a,D)=1 at every visited state, including the start. It is stronger than the *nonzero* rule over a composite wheel.

## Universal nonzero endpoint collars

For odd D≥5, the longest finite forward/backward clean continuations plus one (the first depth at which survival is equivalent to infinite viability) are (3,4), except (2,2) at D=7 and (4,5) at D=13. These are not bounds for joining two endpoints.

Let P be the plane a=0. A state is rejected at depth k+1 iff in P or both children are rejected at depth k. Starting with P, depth 1 adds the line c=−1, a+g=0; depth 2 adds (−2,−3t,4t), t=±1; depth 3 adds (−3,−5t,7t) unless D=7, where these lie in P. At depth 4 only D=13 adds anything, namely (−4,−2t,12t).

For the calculation: both plane pullbacks meet in the stated line since 2 is a unit. At c=−2, a plane and the other line give the depth-2 points; two lines cannot meet since their target slopes differ by 4. If sign s lands on a listed point (C,G,A), the other label is A−2sC; pairing with the plane tests precisely that label against zero. The predecessor is (C−1,G−sC,A−G). On the three point layers the possible integers A−2sC, up to sign, are 0 or 8; 1 or 13; 4 or 20 (last layer only at 13). Different layers cannot be the two targets because their phases differ. Distinct points in the same layer need equal A−G, with differences 14,24,28 respectively. Only the first layer at D=7 needs an extra check: their label difference ±8 is not ±4 mod 7. Identical target points require 2C=0, excluded at each relevant layer. This checks stabilization. Backward motion is conjugated to forward motion with reversed sign by J(c,g,a)=(−c−1,−g,a−g); its starting label is the reverse path's next label. Check the original label separately. The last surviving new forward obstructions have original label A−G nonzero except that the depth-2 points give ±7 at D=7; the line at D=7 still gives a reverse obstruction. This yields the reverse depths.

## No universal unit collar, even with permanently viable prime projections

For every L≥1 there is a squarefree odd modulus and one state with a clean unit path of length L−1 but none of length L, even though every prime projection has an infinite clean path.

Fix phase c=0. A sign word w of length t produces the label
`a_t(w)=a+t g+Σ_{j=1}^t (t+1−j) j s_j`.
Choose a different prime p_w>max(13,L) for every word w of length L. At p_w impose the single terminal condition a_L(w)=0, determining a from g. Fix any protected word v of length L−1. For each of its prefix lengths t=0,…,L−1, substituting for a into a_t(v) leaves a linear polynomial in g with nonzero coefficient t−L mod p_w. Avoid those at most L bad slopes. Its length-(L−1) path then stays nonzero, including at t=0. At phase 0 over p_w>13 every nonzero label is permanently forward viable by the collar description above. CRT now gives one pair (g,a) realizing all these choices. The protected path is unit-clean modulo the product; every length-L word hits zero at its own assigned prime. Thus even a guarantee about permanent viability in *every* local view cannot bound how far down the shared-sign tree an obstruction can occur. This proof uses at most 2^L prime factors; it makes no claim of optimality.

## Small controls and the 1/8 wedge

At modulus 35, (0,0,6) has two first labels 5 and 7: the two prime projections demand opposite signs. For any squarefree wheel with primes ≥5, replace 6 by any mixed-sign square root of 1 to get the same immediate obstruction. The corresponding shear 2a gives the complementary proper gcds gcd(D,2a±2), matching the [modular wedge's split-order certificate](https://github.com/eliottcassidy2000/math/blob/a0cc39b5a1a794cd18676fc28af41618b17fc19b/research/frieze-wedge-all-unit-shears-crt-order-obstruction.md). This does not supply a fast factoring algorithm. The four-vertex tournament stores the forced-sign XOR: in a transitive 1<2<3<4 board flip (1,3) and (2,4) according to the two bits. The triangle counts are 0,1,1,2; the odd count records opposing signs, without identifying the two agreeing marked boards.

An independent finite iteration of the unit recurrence at D=35 gives the exact depth-0 count D²(D−φ(D))=13,475. The numbers *newly* rejected at depths 1 through 10 are 2904,1550,916,490,328,226,26,6,2,2; the next layer is empty. Both (15,15,8) and its sign reflection are first rejected at 10 and individually viable at 5 and 7. The recurrence uses coordinates modulo D throughout.

These are exact statements about wheel transport, not claims about actual prime gaps or a proof of Gilbreath.
