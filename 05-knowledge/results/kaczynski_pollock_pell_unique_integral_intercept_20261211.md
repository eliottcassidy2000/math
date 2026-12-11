# The second Pollock Pell lane lifts integrally only at its first admissible term

The [second sharp slope branch](kaczynski_pollock_segre_second_gap_pell_20261211.md) has A+B√2=(3+2√2)^n, n≥2, x=B²−1, and slopes ((x+A)/2,(x−A)/2,−(x+1+B)/2,−(x+1−B)/2,1). The [seminar's affine gcd test](https://app.slack.com/archives/C0CR5PHT4LR/p1796970492834699) ruled out n=3,…,200 by finite computation. Here is a uniform obstruction: **no n≥3 has an integral intercept with constant sums and cube sums −1.** The first n=2 does, with (29,26,−31,−23,−2) as one intercept. This does not exclude general Pollock constructions.

The equal-sum/equal-cube identity for the two triples forces the three nonzero linear pair-sum factors to match in one of six possible permutations. Their positive slope lists, before pairing, are
 (x,y,z) = (B²−1,((A+1)/2)²,((A−1)/2)²),
 (P,Q,R) = (B²,B(B+1)/2,B(B−1)/2).
Write a_i,b_i for paired slopes, g_i=gcd(a_i,b_i), and ε_i=−1 for b_i=P, +1 otherwise. For an integral lift the affine pair-sum intercepts must take the form (a_i/g_i)z_i,(b_i/g_i)z_i with integral z_i. Equality of the two triple sums and the fixed right-hand entry −1 force the two rows
 U_i=(a_i−b_i)/g_i, V_i=ε_i b_i/g_i
to read U·z=0 and V·z=−2. This gives the necessary D|2 where D=gcd of the 2×2 row minors divided by h=gcd(U_i), as in the seminar note (or extend the primitive row U/h to a unimodular basis).

Put t=(A−1)/2. Since B is even, t(t+1)=2(B/2)² and the adjacent factors are coprime. Hence t+1=c u², t=c'v², {c,c'}={1,2}, B=2uv, with u and v coprime and the base of the undoubled square odd. Thus y=c²u⁴, z=c'²v⁴. Any primes of y,z divide B; consequently gcd(y,Q)=gcd(y,R)=u and gcd(z,Q)=gcd(z,R)=v, while gcd(y,P)=c²u² and gcd(z,P)=c'²v². Also gcd(x,P)=1, gcd(x,Q)=B+1 and gcd(x,R)=B−1. In every pairing gcd(g_i)=1: with x paired to P this is immediate, and otherwise the two remaining gcds are coprime (the doubled factor, if present, is paired with the odd base). Both U and V annihilate g=(g_i), so their cross product is λg, and gcd of its entries is |λ|. To compute λ use the minor on the Q,R columns: its numerator before division by the matching gcds is simply a_Q R−a_R Q. This gives
 D = |a_Q R−a_R Q|/(g_1g_2g_3 h).
The nonzero bounds below also justify the use of the rank-two test.

If x is paired with P, h=1 since that U entry is −1, and D is one of |BA−(B²+1)| or BA+B²+1. These exceed 2 for B≥12. Otherwise x pairs with Q or R, and the U coefficient on that column is respectively B/2−1 or B/2+1, so h≤B/2+1. Denote the other of (y,z) paired to P by c_*² w⁴, so w∈{u,v}; denote the remaining squared slope by a. Cancelling in the same Q,R minor gives
 D = |(B∓1)²−a|/(c_*² w h)
where minus is used if x is paired to Q. For B≥12, A≤3B/2 gives sqrt(a)≤3B/4+1/2 and w≤sqrt(B). Therefore
 |(B∓1)²−a| ≥ (B−1)²−(3B/4+1/2)² ≥ B²/5,
 c_*² w h ≤ 4 B^(3/2),
and D≥√B/20. Thus D>2 for B>1600, in particular every n≥5 since B_5=2378 and the Pell recurrence increases B. For n=3 the six values, in lexicographic order of the permutation of (P,Q,R), are 2029,11831,59,19,11,121; for n=4 they are 68951,401881,695,59,121,349. They follow directly from the displayed formula and rows; none divides 2. The n=2 example verifies the two constant polynomial identities directly, completing the classification.
