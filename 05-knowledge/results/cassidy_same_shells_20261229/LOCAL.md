# Linear measurement count with all large readings erased

**PROVED.** The [bounded recovery](ERASURES.md) works on **any** interval of radius length $H\ge C_0\sqrt M$ inside $[R/2,6R]$. Its hidden corruption allowance is $cH$ readings, in addition to setting every reading above $C\sqrt{\log(2M)}$ in modulus to zero. With $H=C_0\sqrt M$ it needs only $O(M)$ weighted measurements, so $O(R)$ suffice for all dyadic bands $M\le R$. Both constants $C_0,C$ are sufficiently large absolute constants for the fixed cutoffs. The estimates are uniform in the placement of the interval.

This combines the window scale of [the concurrent local inversion](../../../research/torus-hardy-local.md) with resistance to hidden damage. Use the same weighted physical samples $U_M(t_j)$ and lattice of sites as in [the longer proof](ERASURES.md), restricted to the window. To keep the physical support local choose the shell cutoff there to be $R^\sigma/\sqrt M$. The raw shell data involved extend that far past the window at each end. In the unresolved range $M\ge R^\eta$ one may take $0<\sigma<\eta$, so this padding is $o(\sqrt M)$. The number of measurements counts weighted sums, not raw integer disk queries.

## Two estimates without a logarithm

Let $J\asymp H\sqrt M$ be the number of sites, $B=T/\sqrt J$ the normalized exponential matrix as before. For sufficiently large $C_0$ we have
$$
 c_0\mathrm{Id}\le B^*B\le C_1\mathrm{Id},\qquad
 \|B_E\|^2\ll \sqrt M/H+(|E|/H)^{2/3}.                              \tag{1}
$$
For the first assertion bound the hard window above and below by fixed smooth nonnegative functions of $(t-t_0)/H$, with $t_0$ the left end, the lower function supported in $(0,1)$ with positive integral. In the smoothed Gram matrix the diagonal is bounded above and below by positive constants by Riemann summation. By two summations by parts the off-diagonal entries are
$$
 O\!\left((1+H|\sqrt m-\sqrt n|)^{-2}\right).
$$
Indeed the phase increment has modulus less than $1/2$, and the second differences of the weight have sum of absolute values $O(1/J)$. Thus off-diagonal absolute row sums are $O(M/H^2)$, which gives the claim.

For the second assertion partition the window into at most $1+H/D$ intervals of length at most $D$. On one piece with $k_i$ selected sites, the [two Gram kernel bounds](../cassidy_concentration_20261229/MOMENTS.md#a-gram-estimate-at-each-frequency-scale) give the unnormalized squared operator norm at most
$$
                          C_2(M+k_i M^{1/4}\sqrt D).
$$
Insert a smooth frequency majorant equal to one on $[1/4,4]$ and bound the sample Gram matrix by its largest absolute row sum. The near entries sum to $O(M)$ by the grid spacing. Crucially the **squared** norms on separate pieces can be added since their outputs occupy disjoint rows. With $k=|E|>0$, divide the resulting bound by $J$ and take $D=\sqrt M(H/k)^{2/3}$. This proves (1), even when $D>H$.

## Consequences

Equation (4) of [the longer argument](ERASURES.md) uses the actual interval length in its second term. The number erased is therefore $O(\sqrt M/C^2+H/C^6)$. Choose $C_0$ large, then $\kappa$ small, so the second bound in (1) is less than $c_0/2$ on $\kappa H$ sites. The same largest-entry argument gives the $\ell^1$ gap $\gg\sqrt{JH}\|z\|_2$ against damage on $2cH$ sites for small $c$, then take $C$ sufficiently large. The entire fit and rounding proof follows with $H$ replacing $R$ in the sample counts and the original $R^{-A}$ approximation error.

In particular each target radius $s\in[R/2,3R]$ can use the window $[s+H,s+2H]$ with $H=C_0\sqrt M$, disjoint even from the central packet for $M\ge R^\eta$ and the stated choice of $\sigma$. One can instead reuse one list from a common window for the whole integral. Thus the [joint square-class test](SQUARES.md) may form its spectral coefficients from bounded combinations of the very same physical jump sequence, without using the values of any large measurements in the decoding window.
