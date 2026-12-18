# Four coplanar contact directions are exactly Latin hypercubes of order four

Fix the linear extended Hamming shore in dimension d=2^m (m≥3), and allow four directions whose labels form an affine plane in F₂^m. Translate the labels so the menu is the subspace S=F₂². Put b=d/4. The perfect opposite shores with contact directions in S are in bijection with
```
2^(b+1−m) independent Latin hypercubes of order four and arity b−1.
```
In particular there are 24 at d=8, and exactly **55,296² = 3,057,647,616** at d=16 for a fixed plane. Combining with the [three-direction theorem](https://github.com/eliottcassidy2000/math/blob/55a742923794cd510abe41ebb5cfa58b3455281b/research/split-witt-three-directions-exact-block-decomposition.md), exactly 3,055,699,928 of the sixteen-dimensional partners use all four prescribed directions. The 55,296 figure is the established number of labelled ternary quasigroups of order four; see [Krotov–Potapov](https://arxiv.org/abs/0912.5453). No assertion is made for four affinely independent labels.

## Step 1: coordinate cosets and their parity blocks

Use parent words x in the reference code A, with even total parity and zero XOR of all occupied labels. The choice f(x)∈S gives the opposite endpoint x+e_(f(x)). The cover equation of the three-direction theorem applies verbatim: writing f_i for the indicator that f=i, for every syndrome δ≠0 we need
```
Σ_(i∈S) f_i(x+t_i(δ))=1,
t_i(δ)=e_0+e_δ+e_i+e_(i+δ).
```
At syndrome zero the condition is simply Σ f_i=1. Partition the coordinate labels into the b cosets of S. Every t_i preserves their parity vector. The admissible parity vectors are exactly the even vectors with zero XOR of occupied quotient labels in F₂^m/S, so there are 2^(b+1−m), as in the [general parity-block decomposition](https://github.com/eliottcassidy2000/math/blob/119844b4a4f31daee327b37f23194b7fb77bb02f/research/heraclitus-witt-saturated-direction-quotient-and-independent-switches.md). Translation by a suitable word of A identifies any one such block with the all-even block. Work in that block below.

In coordinate coset j the even four-bit word is uniquely described by its inner syndrome s_j∈S and a bit z_j recording whether the local zero label is occupied. The kernel of the inner syndrome is the span of 1111. The only coupled constraint is Σ s_j=0. Call the coset S itself j=0.

## Step 2: all spare z bits disappear from the register

For δ∈S nonzero, the shift toggles z_0 precisely when i is nonzero and i≠δ, and leaves all inner syndromes unchanged. If f took different values at the two z_0 states with all other inputs fixed, one of the three δ tests distinguishes their toggle patterns. The cover count at a z_0 state would then be zero or two, instead of one. So f is independent of z_0.

For a nonzero coset j, vary δ over its four positions, writing δ=representative_j+h for h∈S. The shift t_i adds i to both s_0 and s_j; aside from z_0 it can affect only z_j. Its toggle indicator is ψ_i(h)=1_(h=0)+1_(h=i) modulo two, zero for i=0. For nonzero i the sign (−1)^ψ_i(h) is the negative of the index-two subgroup character with kernel {0,i}; for i=0 it is the trivial character. The four signs are therefore orthogonal. Subtract the two z_j cover equations and vary h. The four coefficients of these orthogonal rows are the z_j differences of the respective f_i evaluated at their fixed shifted syndromes. All must vanish. As the input syndromes vary this proves f independent of z_j. Repeat for every nonzero coset.

## Step 3: the residual register is a quasigroup

Now write f=f(s_1,…,s_(b−1)). On a line in syndrome coordinate j, the cover equation reads
```
Σ_(i∈S) 1{ f(s with s_j shifted by i)=i }=1.
```
This is exactly bijectivity of u↦u+f(s with s_j=u). Therefore the function F(s)=f(s)+Σ_(j≥1) s_j is bijective on every coordinate line, namely a Latin hypercube of order four. The argument reverses, so any such hypercube gives a legal register by f=F+Σ s_j. Each table cell carries 2^b parent words in its parity block; hence the contact histogram is precisely the displacement histogram F(s)+Σ s_j weighted by 2^b and added across blocks.

For d=16 there are two parity blocks and arity three. Inclusion–exclusion for the number genuinely using all four gives 55,296²−4·585,225+6·65,536−4 = 3,055,699,928, using the exact three- and two-direction counts on subsets of this same plane. This makes the multiplication-table analogy literal: it is a quasigroup table after a known additive gauge, not just a shared count or a claim about arithmetic gluing.
