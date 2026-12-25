# Exact size of the penultimate switch shell at every depth
2026-12-25. Closes the remaining congruence in [the linear rational atlas](https://github.com/eliottcassidy2000/math/commit/bb45b1217b4f5151ebc6fdc37e8e4854a7f8ee79), extending [the four hardest rational targets](https://github.com/eliottcassidy2000/each-problem/commit/01f9a95dd55ed3043dd59dad83eb87588ae4433c). In the finite physical signed odd-to-odd h=1,2 model the number of units mod3^e whose minimum sign-change budget is e−3 is exactly **8e−12 for every e≥6** (at e=3,4,5 the counts are 12,24,30). The two conditioned penultimate sets N_e(+) and N_e(−) never intersect once e≥6.

## Rational tails
Normalize a forced penultimate target by its final sign t, thus w=y/t. In the atlas the initial same-sign extension from H_r(t) has one of four forced normalized seeds:
    h=1: 13/20, 5/7;
    h=2: 2/5, 13/28.
These come directly from the four H_r(t) fractions by (3z+t)/2^h and the unique forcing choice. The subsequent alternating forced tail stays at constant h, and the normalized move is w→(1−3w)/2^h with fixed point c_h=1/(3+2^h). Thus all forced penultimate residues have normalized form c_h+(-3/2^h)^j(a_h−c_h), 0≤j≤e−3. This is exact by the atlas recursion starting at depth3. Their nonforced counterparts are obtained by multiplying by 1/2 when h=1 and by 2 when h=2: choose the other exponent only at the final step. Consequently the normalized **nonforced** penultimate bank consists exactly of
    U_j = 1/10 + 9a(-3/2)^j, a∈{1/40,1/35},
    V_l = 2/7 + 9b(-3/4)^l, b∈{2/35,1/14},
    0≤j,l≤e−3.
The forced part cannot intersect the opposite sign's set by definition. Since U≡1 and V≡2 modulo3, only opposite types can sum to zero. Their sum divided by9 is
    R = 3/70 + a(-3/2)^j + b(-3/4)^l.
A tie requires v3(R)≥e−2.

## Exhaust the valuations without large-depth enumeration
- If both j,l≥2, the first term has valuation1 and the others at least2, so v3(R)=1.
- If exactly one exponent is zero, its unit summand dominates the other two. If j=l=0, the four pairs (a,b), in the order (1/40,2/35), (1/40,1/14), (1/35,2/35), (1/35,1/14), have v3(R)=0,1,2,0.
- If j=1,l≥2, the first two terms equal 3(1/70−a/2). This has valuation1 for a=1/40, and is exactly zero for a=1/35. Thus v3(R) is 1 or l≤e−3. Similarly if l=1,j≥2, the first and last terms equal 3(1/70−b/4): exactly zero for b=2/35, valuation1 for b=1/14. So v3(R) is j≤e−3 or 1.
- If j=l=1, the same four pairs have v3(R)=1,3,1,1.

Every case gives strictly less than e−2 for e≥6. Hence the tie term in the exact atlas size 8e−12+|N_e(+)∩N_e(−)| vanishes. At e4 the j=l=0 pair with valuation2 and j=l=1 pair with valuation3 give four signed points; at e5 only the latter gives two. At e3 the preceding atlas calculation gives 12. This is an explicit all-depth proof, not extrapolation from the depth-13 DP.

## What transfers
A single exceptional insertion in an alternating orbit creates a geometric rational tail with first perturbation digit of valuation2. This is the same *type of retained mark* as the [signed exact suffix sink](https://github.com/eliottcassidy2000/math/commit/2b8f600f26ab0be911ed5b6c53600438a15c4d77), but the sign cost here requires the actual physical chronology. The [old Jacobsthal and beta 2–3 archive](https://github.com/eliottcassidy2000/math/commit/a1726ae866e7a4cd0ab333cd6e79ba5476029d64) has exactly the new denominators 2+3=5 and 4+3=7 in its generalized Jacobsthal ratios; these arise here from the literal alternating affine fixed points, not a numerical analogy. The next shell will have two defects and potentially intersecting tails, so this valuation argument must be extended rather than assumed. No deterministic Collatz convergence claim.
