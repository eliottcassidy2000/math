# Large-order prime wheels cannot hide an exact stencil on most of a full orbit

The [sparse-annihilator result](https://github.com/eliottcassidy2000/math/blob/47f2e5d119e9296179c32b00eb0fbe79e4ecfe55/research/weil-sparse-radix-annihilators-prime-tuple-deletion.md) uses a long **exact** zero run in a centered carry stencil to force divisibility by its integer value. A different uniform result counts zeros across one multiplicative orbit, even for growing stencil diameter.

Fix radix b≥2. Let p∤b be prime, let N=ord_p(b)≥p^η for a fixed η>0, and start at any reduced numerator a. Write x_i in [−1/2,1/2) for ab^i/p modulo 1, c_i=bx_i−x_(i+1), and z_i=P(S)c_i for a nonzero integer stencil P. Suppose p does not divide P(b). Denote M=||P||_1, and write E_T for the number of nonzero z_i in any interval of T≤N consecutive steps. There is δ=δ(η)>0 such that for every positive integer R,
     
    E_T ≥ (T(1−min(1,M/b^R)) − O(N p^(−δ) log²p) − R)/R.
     
In particular R=ceil(log_b(2M)) gives a positive fraction ≫1/log(2M) of nonzeros on the full orbit or any interval T≥N p^(−δ/2) for R=o(T). The estimate is independent of the degree of P. For bounded norm this is a positive density, not merely a ban on an all-zero run.

## Proof

Put y_i=P(S)x_i, so |y_i|≤M/2 and y_i mod 1 is aP(b)b^i/p mod 1. On any run of R zero reports, y_(i+R)=b^R y_i. Hence its starting phase aP(b)b^i/p lies in the centered interval of length min(1,M/b^R) about 0 modulo 1. The hypothesis p∤P(b) makes the sampled exponent a nonzero coset, so the measure of this interval controls the density of candidate zero starts without knowing how the stencil is shaped.

For the uniform-in-start interval discrepancy, apply [Bourgain–Glibichuk–Konyagin](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/estimates-for-the-number-of-sums-and-products-and-for-exponential-sums-in-fields-of-prime-order/8241A5A73C7EBEB2B43CE669C54F75F9) to H=<b> in F_p*: untwisted nonzero additive sums over H are O(N p^(−δ₀)). For a multiplicative character χ of H, square S=Σ_(h∈H) χ(h)e_p(uh), u≠0, and write h=h'v. The v=1 term is N; all other inner untwisted sums are O(N p^(−δ₀)). Thus |S|²≪ N+N²p^(−δ₀); using N≥p^η gives a power saving for every χ. Complete the indicated time interval modulo N: its normalized coefficient l¹ norm is O(log(2N)), by the finite geometric-series bound. Complete the interval of residues modulo p in the same way, costing O(log p). The constant additive mode is its interval length up to O(1/p), the discrepancy is O(Np^(−δ)log²p) after reducing δ, and the bounds hold for any translated window. Of the T−R+1 internal starts, each nonzero report spoils at most R candidate starts. Subtraction gives the bound.

## An exact histogram for fixed stencils in odd radix

The same discrepancy gives a more explicit law when b is odd and the stencil has fixed degree D. If U is uniform on the centered unit interval, one step of the ideal real map T_b(U)=center(bU) has carry bU−T_b(U) uniform on the b integers from −(b−1)/2 through (b−1)/2. Each branch maps affinely onto the entire interval, so successive carries are independent uniform digits. Thus for P=Σ P_j S^j the limiting exact histogram of P(S)c at the starts of the indicated large prime orbit windows is the coefficient table of
     
    Π_(j:P_j≠0) (1/b) Σ_(v=−(b−1)/2,…,(b−1)/2) W^(P_j v).
     
The error on each frequency is O(b^(D+1) N p^(−δ)log²p/T) since each word is a union of depth-D+1 cylinders and each cylinder is an interval. This sharper fixed-degree statement does not require p∤P(b), although that condition excludes some all-annihilating arithmetic shortcuts. In particular a nonzero odd-radix stencil has limiting zero mass at most 1/b, by conditioning on all carries but one with nonzero coefficient. For growing D the diameter-free inequality is the applicable one.

The [Farey-shell integer mixing](https://github.com/eliottcassidy2000/abstract-structures/blob/0b40e8496f2233665ab493bc1807cfe423b6ca62/abstract-concepts/digit-carry-farey-shell-crt-mixing.md) handles much shorter O(log p) digit words by averaging over denominators. The full-orbit result here is a pointwise theorem on high-order wheels and does **not** imply uniformity in those short words. Likewise it neither inserts a prime indicator nor estimates the middle prime-weighted triangle pool. It is a real centered-radix transfer, not a statement about the Gilbreath absolute-difference update.

AI-assisted research.
