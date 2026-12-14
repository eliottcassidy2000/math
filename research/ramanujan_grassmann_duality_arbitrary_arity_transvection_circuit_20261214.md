# A transvection circuit hides Grassmann duality until the final marked return

For every m≥2 and every finite field F_q, there are m commuting transvections on V=F_q^(2m) with the following property for **every** 1≤k<m. The complementary Grassmann actions on Gr(k,V) and Gr(2m−k,V) are isomorphic as labeled actions on **every proper subbank** of the m returns. On the full bank their common fixed counts differ, so they are not isomorphic. As always for complementary Grassmann dimensions, the cycle type of each individual word agrees even on the full bank. This extends the [two-return distinction](https://github.com/eliottcassidy2000/math/blob/f3cb713ef2a4c4f5c7f6307aa08188b092e38cb1/research/fermat_grassmann_dual_two_return_separation_flagged_artin_20261214.md) in a different direction: it makes the necessary simultaneous arity arbitrarily large. It is a finite return-bank result, not an absolute shtuka.

## The rank circuit and the marked intertwiner

Take images u₁,…,u_(m−1) independent, and u_m=u₁+⋯+u_(m−1). Take independent covectors φ₁,…,φ_m annihilating their whole span. Use g_i=1+u_iφ_i. All products (u_iφ_i)(u_jφ_j) vanish, hence the returns commute. The image matroid has a single circuit of size m, while the covectors are free.

On a proper subbank J both lists are independent. Choose vectors b_j with φ_i(b_j)=δ_ij (i,j∈J); the u_j are in the common kernel. Complete the u_j to a basis of that common kernel and use the b_j as the remaining vectors. Pair each u_j,b_j as an alternating plane, orthogonal to the other planes and to the kernel complement; put any nondegenerate bilinear form on that complement. The resulting nondegenerate form satisfies
```
⟨N_j x,y⟩ + ⟨x,N_j y⟩=0,       ⟨N_j x,N_j y⟩=0
```
for N_j=u_jφ_j. Thus every g_j preserves it, and taking the corresponding annihilator transports k-planes to complementary planes equivariantly, with each marked generator preserved. The argument also works in characteristic two. In contrast a single word's conjugacy to its transpose need not supply a common intertwiner on the full bank.

## The exact fixed gap counts subspaces meeting all coordinate tests

Write G(a,b) for Gaussian binomials, zero outside their range. For any commuting zero-product rank-one bank, the number of common fixed k-planes is
```
Σ_(S⊆[m]) Σ_(T⊆[m]∖S) (−1)^|T| ·
 G(d−r_φ([m]∖S)−r_u(S∪T), k−r_u(S∪T)).
```
Indeed choose S as precisely the images contained in the plane. The plane must lie in the common kernel of the remaining covectors. Enforce exact S by inclusion–exclusion on extra images T. All images are in all the kernels, so the quotient count depends only on the two indicated matroid ranks, using their jointly named index set.

Compare the circuit bank with a free/free bank on the same d≥2m, whose common fixed counts are symmetric in k and d−k by the same alternating-pair intertwiner. The only differences in the displayed formula are from S∪T=[m]. If A(k) is the increment over the free bank, then A(k)=0 for k<m: below m−1 both terms vanish, and at m−1 the sum of the constant terms is (1−1)^m. For k≥m, put K=k−m+1. The Gaussian recursion gives
```
A(k) = q^K Σ_(j=0)^m (−1)^j binom(m,j) G(d−m−j, K).
```
The sum counts the K-planes in F_q^(d−m) not contained in any of m independent coordinate hyperplanes. It is strictly positive whenever 1≤K≤d−m: extend a line represented by a vector with ones in those m coordinates. Thus at d=2m every nonmiddle complementary pair separates. Explicitly the gap for 1≤k<m is q^(m−k+1) times the number of (m−k+1)-planes in F_q^m not contained in any coordinate hyperplane. For k=1 this is q^m.

At q=2,m=4 the small/large counts are 15/31, 67/155, and 151/203. A direct rank-sum replay checked q=2 for m=2,3,4. The distinction is between remembering **all proper restrictions** and retaining the dependencies of the full family, akin to the [marked tournament observer dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md). Here the dependency is an actual representable matroid circuit, not a scalar coincidence or a comparison of two unmarked spectra.
