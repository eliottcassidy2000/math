# Partial dyadic kernel dimensions recover the internal glue code

**PROVED.** Pure-coordinate cyclotomic axes only. The internal lattice may couple arbitrarily many axes; the result does not cover mixed rational characters or construct an outer augmentation glue.

## Model and exact formula

Use $r\ge1$ long dyadic axes, with $M_i=2^{e_i-1}$ and $e_i\ge2$. On axis $i$, $g_i$ acts by $\zeta_{2^{e_i}}$ and all other $g_j$ act trivially. Write $\pi_i=\zeta_{2^{e_i}}-1$. Let $W$ be a full, stable $\mathbf Z_2$-lattice in the rational direct sum. After rescaling each coordinate we may assume $W_i=W\cap V_i=\mathbf Z_2[\zeta_{2^{e_i}}]$: the intersection is a fractional ideal in the cyclotomic discrete valuation ring. Here $\pi_i$ is a uniformizer, the residue field is $\mathbf F_2$, and $2/\pi_i^{M_i}$ is a unit. For instance, the shifted defining polynomial $(1+X)^{M_i}+1$ is Eisenstein at 2. Write $A=\bigoplus_i W_i$.

For $x\in W$, $(g_i-1)x$ is pure on $i$, so $\pi_i x_i\in W_i$. Thus
$$
A\subseteq W\subseteq \bigoplus_i \pi_i^{-1}W_i.
$$
The quotient $C=W/A$ is a binary linear code on the named axes. It cannot contain a coordinate unit vector: subtract the integral coordinates on all other axes and one would enlarge $W_i$. Conversely every binary linear code without unit vectors defines a stable lattice by inverse image in this interval, with precisely the prescribed intersections. Stability follows because every generator difference lands in $A$.

Let $I$ be any subset of axes and choose $1\le k_i\le M_i$ for each $i\in I$. Define
$$
H(I,\mathbf k)=\bigcap_{i\in I}\ker\big((g_i-1)^{k_i}:W/2W\longrightarrow W/2W\big).
$$
With $p_I$ the coordinate projection of the code (puncturing to the axes of $I$),
$$
\boxed{\dim H(I,\mathbf k)=
\sum_{i\in I} k_i+\sum_{i\notin I}M_i-\dim p_I(C).}
$$

**Proof.** Each test applies on one axis only. Its value is already in $W_i$ and it vanishes mod $2W$ precisely when it lies in $2W_i$, because $2W\cap V_i=2W_i$. This forces $x_i\in\pi_i^{M_i-k_i}W_i$, including integrality even when $k_i=M_i$. Thus the codeword of a kernel vector must vanish on $I$. Conversely every codeword vanishing on $I$ has a lift satisfying all the tests: its coordinates on $I$ are already integral and can each be adjusted to zero by subtracting an element of $A$. The integral part of the kernel before passing to $W/2W$ therefore has dimension $\sum_{i\in I}k_i+\sum_{i\notin I}M_i$ modulo $2A$, with another $\dim\ker(p_I|_C)$ dimensions from the attainable codewords. All of $2W$ lies in the preimage of the kernel and $2W/2A$ has dimension $\dim C$ by scaling. Subtracting it gives the formula.

## What the kernel sees

* For all axes tested at depth two, the dimension is $2r-\dim C$. In the [two-axis construction and cap](fermat_absolute_shtuka_two_long_dyadic_axes_20261210.md), the only nonzero internal code possible is $\langle 11\rangle$; it leaves three, not four, simultaneous detector dimensions. This argument bounds an outer glue only if its detector image is already known to lie in the simultaneous kernel.
* The entire labelled subset profile recovers $C$, not just $\dim C$. Use depth $k_i=M_i$ to read $\dim p_I(C)$ from the deficit from $\sum_j M_j$. In a generator matrix for $C$ this is the rank of columns indexed by $I$. The minimally deficient sets are precisely the minimal supports of nonzero words of $C^\perp$. Over $\mathbf F_2$ each such support specifies its word, and these words span $C^\perp$: repeatedly subtract one of minimal support inside any nonzero word until it vanishes. This reconstructs $C$ and then $W$ between the fixed normalized endpoints.
* **Hostile to aggregate dimensions.** On three axes take $C_1=\langle110\rangle$ and $C_2=\langle101\rangle$. Both have all-axis depth-two kernel dimension five. Testing axis 2 alone gives a loss of one for $C_1$ and zero for $C_2$. Even on equal-length axes the full aggregate has discarded a named coordinate, not a numerical precision digit.

## Cross-topic handoff

The [LRC frontier](../../00-navigation/CURRENT-FRONTIER.md#lrc14) keeps labelled residue incidences that a rank or Hamming count can forget. Here the exact map is different: intersection tests on named dyadic operators give a binary column-rank function, and its circuits recover the lost internal gluing. It preserves the internal code in this pure-axis interval, not the outer augmentation obstruction, any runner phase, or a loneliness predicate. The next test is whether a similarly complete family exists in a mixed rational model, where one generator difference is no longer a pure-axis probe and $2W\cap V_i$ does not isolate the entire test value.
