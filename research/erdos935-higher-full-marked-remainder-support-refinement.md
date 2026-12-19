# Named remainder supports sharpen the short-window higher-full count

The [generic short-window bound](https://github.com/eliottcassidy2000/math/blob/0c92aa93833830a7f8cdf9a249c98446fdb2ae14/research/erdos-higher-full-short-window-two-shell-switch.md) treats all r−1 possible retained exponent remainders. Keeping their actual support gives a hierarchy. For example, at r=3, consider fixed-fraction outliers whose first two sites have no retained prime exponent congruent to 1 mod 3. The number in every dyadic band is O(X^(1/4)), and the number in every window of length at most X^(10/11) is O(X^(2/11)). This does not assume the missing residue condition at any other site.

## General named version, fixed fraction

Fix r≥3 and a block length k≥2. Restrict to outliers with discarded factor at most a fixed constant. At two specified distinct sites prescribe allowed nonzero exponent remainders R_i⊆{1,…,r−1}. Both sets may be empty, in which case the estimate at the end applies.

For both R_i nonempty write s_i=min R_i and let t_i be the second smallest when there is one. Define
```
alpha=(r−1)/r,      M_H=H X^(−alpha),      M_E=X^(1/r)
beta_(i,H)=s_i/r
beta_(i,E)=(r+s_i)t_i/[r(r+t_i)]   if a second remainder exists
beta_(i,E)=(r+s_i)/r              otherwise.
```
Put tau_(i,h)=1/beta_(i,h). The number of starts in [X,X+H], 1≤H≤X, is bounded, up to constants depending only on the fixed data, by the maximum of 1 and the four terms
```
( M_h^tau_(0,h) M_g^tau_(1,g) )^(1/(1+tau_(0,h)+tau_(1,g))),
h,g∈{H,E}.
```

Indeed write each marked site as a u^r times the product of b_j^(r+j) for j∈R. The cofactor a lies in a fixed bank by the bounded small-prime seam. Normalize the core height B by the smallest exponent r+s. Then the count of B≤Y is O(Y), summing out every coordinate except b_s with a convergent exponent greater than one. For B>Y the root switch gives u≪X^(1/r)Y^(−(r+s)/r). At fixed u and other coordinates, the b_s interval length is O(H times its upper endpoint divided by X). Summing interval lengths over the other coordinates and u gives O(M_H Y^(−s/r)). For integer rounding, the number of other vectors is O((X/u^r)^(1/(r+t))) if a second allowed remainder exists. Summing over u gives O(M_E Y^(-beta_E)). If no other remainder exists, count just u, giving the stated single-remainder exponent.

If both cores lie below their cutoffs there are O(Y_0Y_1) named coefficient pairs, and each pair admits at most one start in the dyadic band by the [integer determinant argument](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md). Take Y_i=max_h (M_h/T)^tau_(i,h) with T the claimed bound. If a cutoff is below one, the corresponding site alone gives O(T) by counting all cores at cutoff 1/2. Otherwise every large-core count and also Y_0Y_1 is O(T). If both supports are empty, the finitely many cofactor pairs alone suffice.

For identical nonempty supports the mixed term lies between the two pure terms by weighted geometric interpolation. At r=3 and R={2}, the pure terms are (H/X^(2/3))^(3/4) and X^(2/11). Across a full band the first term is X^(1/4); it does not exceed X^(2/11) until H reaches X^(10/11). The improvement is for a marked stratum, not the unresolved unstratified pointwise bound.
