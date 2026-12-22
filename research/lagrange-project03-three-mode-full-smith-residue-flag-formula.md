# Three wild modes: the full raw Smith profile from two residue flags

This extends the [two-mode upper-half shift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01ccaab79576c3cca31efb105d188a59716aaff3/research/two-mode-wild-raw-smith-upper-half-lift.md). For three modes there is an extra rank test, not just a merge and shift of the three transport lists. It is a local coefficient calculation on the published model, not a descent theorem.

Work over R=Z₃[ζ₃], write π=ζ₃−1, and put n=D+1 for the number of coefficients per polynomial. Assume the raw phase bank contains each class c=0,1,2 and N=3 divides L. Let t_(c,j) be the one-mode raw transport valuations in the common Y-coordinate, *including* the valuation 2j of the rescaling by 3. These are the marked Newton transport lists, so their Newton roots all satisfy Y≡c mod 3. For each precision h define
```
r_c = #{j : t_(c,j) < h},      s_c = #{j : t_(c,j) < h−1},
I_c(d) = (Y−c)^d · F₃[Y]_{<n−d} ⊂ F₃[Y]_{<n},
ρ = dim(I_0(s_0)+I_1(s_1)+I_2(s_2)).
```
If A_h is the base-3 logarithm of the index of inputs whose raw data vanish mod π^h in all reads, then
```
A_h = Σ_(c,j) (h−t_(c,j))_+ − Σ_c r_c − (n−Σ_c r_c)_+ + ρ.
```
The number of Smith entries <h is A_h−A_(h−1). In particular the formula recovers each digit count for unequal as well as equal phase banks.

## Why two residue layers suffice

In the phase polynomial coordinates Q_c=Σ_i ζ₃^(ci)P_i, the integral Fourier image M has determinant valuation 3 for each coefficient (the three pairwise root gaps each have valuation one). Its cokernel is killed by π², since v_π(3)=2 and the inverse Fourier matrix has denominator 3. In the ring R/π²=F₃[π]/π² the relation is particularly simple:
```
(Q_c)_c = (f+π(g+c k))_c,    f,g,k ∈ F₃[Y]_{<n}.
```
Indeed ζ₃^(ci)≡1+ciπ. The zeroth-order coefficient sum and first-order weighted sum giving f and k are independent linear forms over F₃, and g is free in the next input digit.

Let B_h be the product transport lattice before imposing the Fourier image. Its index is 3^(Σ(h−t)_+). Its reduction modulo π² in each chart consists of f_c+πg_c with f_c∈I_c(r_c) and g_c∈I_c(s_c). This follows in the marked Newton basis: a required valuation of at least two kills the first two layers, exactly one leaves the second layer, and zero leaves both. Because the Newton roots are c modulo 3, their reductions modulo π² are exactly the powers of Y−c without a π correction.

In the intersection with M, the common f has dimension (n−Σ r_c)_+, by the coprimality of the three powers at distinct residues. The three g+c k must be elements of I_c(s_c) and sum to zero over F₃; conversely every such triple with sum zero comes from g,k. Their allowed dimension is Σ_c(n−s_c)−ρ. Taking the difference between the dimension of B_h modulo π² and this intersection gives the extra B_h-to-M cost. Subtract the ambient Fourier index exponent 3n to get the displayed formula. This is the [residue-tree gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A03/A07: the second layer depends on a sum of flags, not only on their dimensions.

## Short full banks

With L=N=3, each t-list is (0,2,4,…,2D). For D=1 the raw Smith list is (0,0,1,3,4,4); for D=2 it is (0,0,0,3,3,3,6,6,6), rather than the tensor list (0,1,2,2,3,4,4,5,6). In degree two the rank ρ of the three tails is 3 at common s=0,1,2, and zero at s=3. At s=2 this is the invertible coefficient matrix of the three squares (Y−c)² over F₃; s=1,0 contain the same span. The largest losses still agree with the known worst-case budget.

No identification with mixed-characteristic absolute descent is implied. For p≥5 the Fourier lattice has more than two surviving layers; the single sum of three residue flags is not a proof for those layers.
