# Exact zero-minor boundary optimum and a second five-direction phase (pass 164)

Directory 000103: operational technology excluded. Independent extension of [unequal-leverage bipyramid](https://github.com/eliottcassidy2000/math/commit/30ed222106d90052892c765321355a134cb7fcf7). The user seeks geometry forcing the Frobenius variance. We now solve a different natural stratum globally: rank-two projectors in dimension5 with at least one zero Plücker minor, for any distinct unit-circle eigenvalues alpha, alpha+beta.

Put B=|beta|² in (0,4], C'=3/B−1>=−1/4. For edge weights e_ij=det P_ij>=0 (sum over i<j=1), p_i=sum_j e_ij, normalized degree-two variance is

    V = sum e_ij² −1/10 + C' (sum p_i²−4/5).

**Exact boundary theorem:** Among all rank-two projections with at least one e_ij=0, minimum V is

    (1+3C')/[10(9+15C')] = (9−2B)/(450−60B).

At B=4 this equals1/210, actual variance16/210=8/105≈.07619048, strictly lower than the weighted bipyramid's .1076035. Unique optimal edge weights up to permuting zero-pair labels have a single zero e_12; six cross entries z, three remaining entries w, where

    z = (1+2C')/(9+15C'), w=1/3−2z.

Proof: relax to all nonnegative edge weights sum1 with e_12=0. On the zero-sum tangent subspace the quadratic Hessian is positive definite: K5 incidence BB^T=3I+J, rank on zero-sum gives eigen3, so smallest coefficient >=1+3C'>0. Strict convexity plus permutations of the zero pair and other three labels imply unique minimizer is constant on each edge orbit. Put six cross weights z, remaining three w=(1−6z)/3. Then p values 3z twice, (2/3−2z) thrice. Direct substitution gives

    V(z)=(18+30C') z²−(4+8C')z+7/30+8C'/15.

Its unique minimizer as above, interior 0<z<1/6, and value rational target. This lower bound is realizable by actual rank-two P: duplicate one north Bloch direction with individual leverage a=3z; three other directions regular triangle at latitude h=−2a/(3b), leverage b=2/3−2z. Weighted Bloch sum0, |h|<1 since z<1/6. Then cross minor =ab(1−h)/2=ab/2+a²/3=z; in triangle minor (3/4)b²(1−h²)=w; duplicate pair zero. Thus the relaxation is exact over the entire zero-minor boundary, not hypothetical coordinate data.

## Two-family crossover
The weighted bipyramid objective f_B from pass163 has unique minimized value V_bip(B), derivative −10delta(B)²/B². Its second derivative in delta is at least20/B−4, so |delta|<=B/[125(5−B)]<=B/125 and |d V_bip/dB|<=.00064. Boundary V_bnd derivative −360/(450−60B)² has magnitude at least .001777... on (0,4]. Hence difference V_bnd−V_bip strictly decreasing, exactly one crossing. At B3, boundary1/90 exceeds equal-bipyramid9/1250 and hence weighted-bipyramid value. At B4, boundary1/210 below V_bip (strong convexity f''>=1 bounds gain from delta=0 by at most .032²/2=.000512). Crossing numerical B*=3.7243024496057..., uniquely characterized by these explicit formulas.

For B<B*, an actual bipyramid improves on the ENTIRE zero-minor boundary, so any true global optimizer must have all ten e_ij positive. For B>B*, a zero-minor duplicated-pole chart beats all weighted bipyramids; this does NOT yet prove global optimizer lies on boundary. There may be intermediate interior geometry. The transition is a rigorous two-stratum comparison and new global boundary exclusion for lower phase distances.

## Three atlas roots
- [Convex pinwheel factor pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md): real shape and exact seam coordinates distinct.
- [Adaptive mass lattice retuning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md): retune before declaring symmetric optimum.
- [CRT Hamming slice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md): an actual constraint (zero pair here) changes the full convex region.

This produces a different five-point geometry: duplicate a pole then use a weighted triangular ring, with exact Frobenius minor loss. No global Artin or absolute-shtuka conclusion.
