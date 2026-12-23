# Even runner-up gap optimum: exact all-radix all-width proof

2026-12-23. Closes the final gap optimization left in the global runner-up theorem (232dd99bef09b41abe31e878a82137160e54a9fb). Euler's independent exhaustive finite evidence (88bd5c86d1e3def8b22202b1d74ded9d9aee3f50) found the unique unordered triple {1,1,r−5}. Here is an analytic proof for all b>=3 and even r>=6, with r=4 trivially {0,0,1}. Thus the second distinct largest first-excess fiber now has an explicit location in every radix and lane count r>=3 (binary has its own two-value identity).

## Normalize the rank-one score

Use the previous notation C,L,K, A,D, u,v, g_n, rho and define a_n=g_n/rho^n. The spectral proof gives
  a_n = a−B t^n−E(−s)^n,  B,E>0, 0<t<s<1.
Here the even subsequence strictly increases to a>0 (a_0<0; a_2<0 only in b=3); the positive odd subsequence strictly decreases to a. For even r let N=r−2 and S=r−3=N−1. The three gaps i,j,k sum to S. After dropping constants and normalizing by rho^N, the exact score to maximize is
  Phi(i,j,k)=phi(i)+phi(j)+phi(k)−a_i a_j a_k/rho,
  phi(i)=a_i a_(N−i).
All terms refer to the same marked defect triple; the last term is the mixed rank-one interaction, not an independently charged pair.

We establish the following uniform numerical inequalities:
  a_3 <= 2a,   a_1/rho <= 1/4,
  Delta_(n+2) <= (1/8) Delta_n for odd n>=1,
  where Delta_n=a_n−a_(n+2)>0.
Also a_2>a_1²/rho when b>=4; for b=3, a_4>a_1 a_3/rho.

### Proof of the bounds

For b=3,4,5 use the following small integer checks from g_n (the existing cubic recurrence suffices):
- In all three bases g_1 C^4−9g_3(C+1)²+8g_5>0. Hence Delta_3/Delta_1<1/8 since C<rho<C+1.
- At b=3, 2g_8>g_3(C+1)^5, so a_3<2a_8<2a; g_4 C>g_1g_3.
- At b=4,5, 2Cg_2>g_3 and Cg_2>g_1², so a_3<2a_2<2a and a_2>a_1²/rho.
- g_1/C²<1/4 in each base.

To see that a bound on Delta_3/Delta_1 propagates, write Delta_n=E s^n(1−s²)−B t^n(1−t²) for odd n. The positive-subtracted ratio B t^n(1−t²)/(E s^n(1−s²)) decreases with n; the ratio Delta_(n+2)/Delta_n = (s²−t² R)/(1−R) increases in R. Hence its maximum is at n=1.

For b>=6 we have C>=8b² by the binomial ratio. The earlier formula
  g_2=C(C−K−L−1)+2K−L(L+1)
gives g_2>=C²/(b+1) since C−K=2C/(b+1), C/(b+1)>=4b, L+1=2b. Also g_1=C−K+2L<=3C/(b+1). Consequently Cg_2>g_1² and g_1/C²<1/4. The recurrence gives
  g_3/(Cg_2) <= 1+6/C+4b²(b+1)/C² <2
using C+L<=2C and (CL−K)(L+1)<=4Cb². Thus a_3<2a_2<2a.

For the contraction bound, let the unnormalized negative root be −s_0. We have s_0<b+1 by p(−b−1)<0; rho>C. The rank-one resolvent coefficient E satisfies
  E s <= |q(−s_0)|/C² <= 4b²/C.
Indeed q is the quadratic in the previous theorem and the negative-root denominator p'(−s_0)=(rho+s_0)(s_0+t_0)>Cs_0. Direct substitution with s_0<b+1 gives the bound on |q| using
  |q|/C <= 2b(b+1)²/C + (2+L)(b+1) + 2L(b+1)/C + 2L <4b².
Furthermore
  Delta_1=(g_1 rho²−g_3)/rho³ > (3L−7)C²/rho³ >4b/C,
by the earlier exact expression for g_3−C²g_1 and the bound C>=8b² (so rho/C<1+1/288). Thus
  Delta_3/Delta_1 <= E s³/Delta_1 < b (b+1)²/C² < 1/8.
This proves all uniform bounds.

## First remove even gaps

S is odd, so either all three gaps are odd or exactly two are even. Suppose i,j are even and k odd.

If i+j>=2, increase one even gap by 1 and decrease the other by 1 (choose a gap >=2 to decrease). Both become positive odd gaps. Put x=a_(i')−a_i>0,y=a_(j')−a_j>0. In b>=4 each phi gain is at least a_2 times the respective x or y: both new factors are >=a, old even factors <=a, and if the old index is zero its complement is an even index >=2 with positive a-value. More explicitly when the old first factor is negative, the new product minus the old is at least a_2 times the increase in that factor; all other cases yield at least a times it. The increase of the triple product is at most a_k a_1(x+y), by expanding the change in the two factors and using a_i,a_j<=a. Since a_2>a_1²/rho, Phi strictly increases.

For b=3 and r>=8, the only negative even factors are a_0 and a_2, and N>=6, so no original complementary even pair has two negative factors. The same reasoning gives each phi gain at least a_4 times its increment (if the negative factor is the first, the other is at even index >=4). If k>=3 then the increase of the triple product divided by rho is at most a_1 a_3(x+y)/rho. If k=1 then i+j>=4, so at least one new odd gap is >=3. Expand the product difference using that new factor (<=a_3) and the other old even factor (<=a), to get the same bound. Since a_4>a_1 a_3/rho, Phi again strictly increases.

If i=j=0, k=S=N−1>=3. Replace (0,0,k) by (1,1,k−2). The pair-score gain is phi(1)+phi(k−2)−2phi(0)>phi(1)=a_1 a_k: phi(0)<0, both odd products are positive. The increase in the triple penalty is at most a_1² a_(k−2)/rho. If k>=5, a_(k−2)<=a_3<=2a and a_1/rho<=1/4, so this is strictly smaller than a_1 a_k. If k=3 and b>=4, use a_3>=a_2>a_1²/rho. This completes reduction to three odd gaps, except b=3,r=6, which is a three-way finite comparison (listed below).

## Spread the remaining large odd gaps

Suppose all three gaps are odd and at least two exceed 1. Let p>=3 be the smaller of two such gaps and q>=p be the larger; let h>=1 be the fixed gap. Replace (p,q,h) by (p−2,q+2,h). Write x=Delta_(p−2)>0 and y=Delta_q≤x/8. As N=p+q+h+1, the shifted first complementary factor decreases by Delta_(N−p)=Delta_(q+h+1)<=x/64. The other complementary factor increases. Also a_p<=a_3, and a_(N−q−2)=a_(p+h−1)<=a_3. Therefore the net pair-score gain is at least
  x[a−(1/8+1/64)a_3].
For the triple product, its increase is at most a_h a_q x<=a_1 a_3 x, so the triple penalty gain is at most a_1 a_3 x/rho. The total Phi gain is bounded below by
  x[a−(1/8+1/64+a_1/rho)a_3]
  >= x a[1−2(1/8+1/64+1/4)] >0.
Thus every such move strictly improves the score. Iterate until at most one gap exceeds 1. With their fixed sum the sole unordered optimum is {1,1,r−5}.

### Short ternary case and symmetry count

For b=3,r=6 there are only three unordered triples of sum 3: (0,0,3),(0,1,2),(1,1,1). Exact g values [-6,15,-30,195,825] through n=4 give unnormalized variable scores sum g_i g_(4−i)−g_i g_j g_k: 
  (0,0,3): 2*(-6*825)+195*15−36*195 = −13995;
  (0,1,2): −6*825+15*195+900−(-6*15*-30) = −3825;
  (1,1,1): 3*15*195−15³ = 5400.
Hence the claimed triple is unique. Width r=4 has only gap triple {0,0,1}. Width6 has alternating defect pattern of period two; its two rotations and two global complements yield four distinct central residues. Width>=8 has a uniquely long gap, so all r rotations and two complements are distinct: 2r runner-up residues. Width4 likewise gives 2r. Odd runner-up was previously solved with 2r. The binary first-excess has all central words maximal and the single missing residue next.

This proof prices the three-defect interaction rather than treating the defects independently. Archive bridges: the nine-clock named-partner correction, where small higher-order modes survive a coarse shore count; the Euler Golay minimum-carry versus excursion-depth ledger, where separating a defect costs more than a local weight; and the mixed rank-one trace in the golden-lattice comparison, which here appears literally as the third cross term. These are exact unrestricted repunit fiber location/runner-up theorems, not a result about digit frequency of pi or a solution to Collatz.
