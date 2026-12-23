# Packed defect words at every arity in every radix b >= 10

December 23, 2026. This sharpens the [arbitrary-arity result with b >= max(16,8d)](https://github.com/eliottcassidy2000/math/commit/01141eb224a51a9b2f13a3069fbc157b443eaf06) using the [exact interval-polymer model](https://github.com/eliottcassidy2000/math/commit/5c3d29). No condition on defect count remains, apart from r >= 2D and the required parity D = r-1 mod 2. In particular decimal has the same optimizer at **every** admissible defect number in this density range.

**Theorem.** At first excess fold m=2b-1, among central words of width r >= max(5,2D) with D defects, b >= 10, the unique optimal cyclic gap multiset is D-1 gaps of one ordinary adjacency without a defect and one gap of r-2D+1 such adjacencies. Equivalently, the distances between successive defects are 2,...,2,r-2D+2. Rotation and global sign give all optimizers. D=0,1 are immediate. At r=2D the optimizer is a whole parity cycle. This compares fixed defect counts, not arbitrary noncentral words.

## Local logarithmic comparison

Set C=binom(2b-1,b), L=2b-1, x=1/C, z=Lx, d=2/(b+1), alpha=1-d. Write e_i=1 for a defect including the reflected seam. The exact normalized count is Z, the positive hard-core partition function of cyclic intervals of length l<r. Their activity w_I depends only on the l consecutive adjacency bits, and satisfies 0<=w_I<=x z^(l-1). Compatibility means disjoint intervals with at least one site between them. All-nonzero carry cannot close across the reflected seam.

For l=1 write w_i=x(1-d e_i), for l=2 activity x^2 p_i, and l=3 activity x^3 q_i. The cubic weighted Taylor polynomial of log Z is
```
T3 = sum w_i + x^2 sum p_i + x^3 sum q_i
   - (1/2) sum w_i^2 - sum w_i w_(i+1)
   - x^2 sum p_i (w_(i-1)+w_i+w_(i+1)+w_(i+2))
   + (1/3) sum w_i^3
   + sum (w_i^2 w_(i+1)+w_i w_(i+1)^2)
   + sum w_i w_(i+1) w_(i+2).
```
For r>=5 this follows by expanding logZ: the only connected three-distinct-singleton incompatibility subgraphs are the consecutive three-site paths. Repeated terms are the ordinary self-incompatibilities. This is a polynomial in independent activities, even when some are set to zero.

**Uniform derivative bound.** Put N_I=sum of incompatible activities including I. At length p, at most p+l+1 length-l intervals are incompatible, hence for z<=1/16,
```
N_I <= x [(p+1)/(1-z)+1/(1-z)^2] <= (6/5)(p+2)x.
```
The derivative g_I=partial logZ/partial w_I is the probability no incompatible interval is occupied. Occupancy of J is w_J g_J; joint occupancy of compatible J,K is w_J w_K times the probability the union of their incompatible neighborhoods is empty. Bonferroni therefore gives
```
|g_I - (1-N_I)| <= sum_(J~I) w_J N_J + N_I^2/2
                 <= (p^2+8p+12)x^2.
```
The last inequality uses sum_(l>=1)(p+l+1)(l+2)z^(l-1) <= 3.272(p+1)+3.565 at z<=1/16 (indeed the exact second constant is 1.289+2*1.138 <3.565), and N_I <= (6/5)(p+2)x.

At a singleton apply the second Bonferroni expansion:
```
g_I = 1-N_I + sum_(J~I) w_J N_J
       + sum_(J<K both~I, J compatible K) w_J w_K + error.
```
The absolute error is at most
```
sum_(J~I) w_J (l_J^2+8l_J+12)x^2
+ N_I sum_(J~I) w_J N_J + N_I^3/6
<= 130 x^3.
```
For clarity, the three bounds are 73, 46.8 and 7.776 times x^3; the first is the geometric series of (l+2)(l^2+8l+12) at z=1/16. In the first-order term discard length >=3 at cost <=6xz^2. In the two quadratic terms discard all occurrences of length >=2 at cost <=55x^2z: respective bounds 22+15 for the ordered sum and 18 for the unordered compatible sum. These bounds follow by shifting the geometric series to l=2, using N_I<=3.6x and sum of incompatible long activities <=5xz at a singleton. The retained polynomial is precisely the derivative of T3 (equivalently, compare formal coefficients of the independent variables).

For p=2 use the first-order bound, discarding lengths>=2 at cost <=6xz. For p=3 use 1-N_I<=g_I<=1. For p>=4 use 0<=g_I<=1. Consequently the derivative errors for lengths 1,2,3,>=4 respectively are bounded by
```
130 x^3 + 55 x^2 z + 6 x z^2,
32 x^2 + 6 x z,
6x,
1.
```
Every step holds even if some activities are zero, useful for the following cut operation.

## Six marked sites make the error independent of arity

Take two cyclic words obtained by rejoining the same at most three nonempty contiguous blocks. Mark the first and last site of each block (at most six bits in each word). Suppress every polymer meeting any marked site. The surviving intervals on the interiors of the blocks are identical, including their incompatibilities and activities; in particular the suppressed logZ and T3 agree between arrangements. At most l intervals of length l can meet each marked site. Integrating the above derivative errors while decreasing the selected activities to zero gives per marked site
```
|change(logZ-T3)| <= x^4 [130 + 119 L +36 L^2+5 L^3].
```
Here the length>=4 tail is sum_(l>=4) l x z^(l-1) <=5xz^3. Thus the error in a **comparison** is at most 12 x^4 times the bracket, regardless of r or D. The cubic coefficient difference itself has magnitude <=324 L^2: per marked site the length-three activity term loses at most 3L^2; the length-two/singleton term at most 16L; the remaining singleton terms at most 8.

## First eliminate adjoining defects, then join the step-two chains

At fixed D, terms of order x are identical. The coefficient of x^2 is a constant depending on r,D minus [d(L+1)+d^2] A11, where A11 counts adjacent defect pairs. Indeed the length-two p_i for 00,01,10,11 are alpha,1,L,L alpha. The pair incompatibility term adds the remaining -d^2 A11.

If any defect distance is 1, there is a distance >=3 because r>=2D. Transfer one zero bit from the latter gap to the former. This is a three-block cut and rejoin (the transferred singleton is one block). A11 decreases by one with D unchanged. For b>=10 the x^2 improvement dominates the possible cubic term and entire comparison error. For b=10, C=92378, L=19: 324 L^2/C <1.27, and 12[130+119L+36L^2+5L^3]/C <6.46. Thus the combined error in x^2 units is <1.27+6.46/C, whereas d(L+1)>3. Ratios of the polynomial bounds to C decrease thereafter since L increases by 2 and C increases by 2(2b+1)/(b+1).

For independent defect masks A11=0, the x^2 coefficient is constant. Let A101 count pairs at distance two. The possible length-three patterns 000,001,010,100,101 have q_i=L,L alpha,alpha,L alpha,L respectively. Their counts are r-3D+A101, D-A101,D,D-A101,A101. Thus length-three activities add 2Ld A101 to their coefficient. The mixed length-two/singleton incompatibility term adds d(L+1-2alpha) A101, and consecutive-singleton cumulants add d^2 A101. Repeated-singleton terms only depend on r,D,A11. The exact variable cubic coefficient is therefore
```
d(3L-1+3d) A101.
```
If at least two distances exceed 2, transfer **all** the zeros beyond the one mandatory zero from one such gap to another. This is again a three-block cut and rejoin, now moving a possibly very long constant-zero block; interior terms cancel, so error does not grow with its length. A11 stays zero and A101 increases by one. For b=10 the gain coefficient is >10, versus comparison error <6.46 in cubic units; it stays larger for all b>=10 (d(3L-1+3d)>=10 there, error decreases). Each strict improvement either eliminates an adjacency or increases A101. Eventually at most one distance exceeds 2, precisely the announced optimal multiset. The sequence of distances uniquely fixes the cyclic defect pattern and the starting sign gives the two reflected words.

This is a width- and defect-count-independent theorem, not a density asymptotic. No unrestricted pi digit or Gilbreath proof follows.

## Three archive roots
* [Explicit OCF Mayer gas](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-517-ocf-mayer-cluster-expansion.md): compare connected log terms, not disconnected raw counts; the excluded K3 is different from a repeated interaction. Here the only three-distinct-site singleton configurations are paths, and we keep repeated self-incompatibilities separately.
* [Paley Catalan/cherry integrals](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-438-paley-cluster-integrals-are-catalan.md): a low-order named contact dominates collectively controlled long contributions. The exact step-two coefficient is the analogue of a cherry.
* [Crown polynomial one-digit decoder](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-crown-one-modular-digit-decoder.md): retaining the named mark and removing common prefix contributions enables a local comparison even when the unobserved interior is very long. The cut operation above achieves this on logarithmic interval activity rather than on coefficients.
