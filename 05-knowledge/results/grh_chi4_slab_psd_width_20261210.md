# A 2.55× lower width barrier for nonnegative Dirichlet beta GRH gates

Assume GRH for \(\beta(s)=L(s,\chi_{-4})\). For every nonzero nonnegative \(C^1\), piecewise \(C^2\) kernel \(K\) supported in \([1/R,1]\), with finitely many smooth pieces and bounded second derivative on them, put
\[
              H_K(X)=\sum_p \chi_{-4}(p)p^{-2}K(X/p).
\]
If \(1<R\le 51/20=2.55\), then \(H_K(N)>0\) for arbitrarily large integers \(N\). Thus the [explicit 4.34× prime-window equivalence](grh_chi4_narrow_shifted_window_20261210.md) cannot extend to this width in the stated nonnegative-kernel class. This is not a sharpness claim at 2.55 or an obstruction to signed kernels.

The improvement in the positivity test is **eight coupled frequency directions in a narrow slab**. Unlike a rectangular box of frequencies, the slab permits large integer coefficients to cancel in physical height; all actual pair differences still lie below 58.061, within the first 25 certified positive zeros. No infinite or unverified linear-independence assertion is needed.

## 1. A weighted slab form of the Bohr obstruction

Let \(\sigma=3/2\), \(M(s)=\int K(v)v^{s-1}\,dv\), and \(a_\gamma=M(\sigma-i\gamma)/M(\sigma)\). As in the [conductor-three positivity argument](grh_chi3_window_psd_barrier_20261210.md), the compact explicit formula, on GRH, gives
\[
 -\frac{X^\sigma\log X}{M(\sigma)}H_K(X)=G(\log X)+o(1),\qquad
 G(t)=\frac12+\sum_\gamma a_\gamma e^{i\gamma t}.
\]
The zero sum is absolute, by two integrations by parts and the Dirichlet zero count. For beta the formula and its sign are as in the [table-free beta proof](grh_chi4_table_free_resolvent_window_20261210.md): first weight primes by \(\log p\) and integrate \(p^{-u}\) for \(u\ge0\). Prime squares have principal character, apart from the excluded prime 2, and the unconditional prime number theorem gives the constant \(1/2\) uniformly on \(0\le u\le1\) before concentrating at \(u=0\). Higher powers and trivial zeros are negligible, and \(u\ge1\) costs \(O(X^{-2})\). In particular no zeta RH is used.

If the integer sign were eventually nonpositive, uniform continuity of \(G\) and the shrinking mesh of \(\log N\) would imply \(G(t)\ge-o(1)\) as \(t\to\infty\). The Bohr mean of \(G|\sum_\lambda z_\lambda e^{i\lambda t}|^2\) would then always be nonnegative. This says that its finite difference matrices, with diagonal \(1/2\) and off-diagonals the zero coefficients at those differences, are positive semidefinite.

Let \(g_1,\ldots,g_d\) be distinct positive simple zero ordinates, and let \(f:\mathbb Z^d\to[0,\infty)\) have finite support. Suppose the frequencies \(\lambda_{\bf n}=\sum n_i g_i\) on its support are distinct and the only nonzero differences equal to zero ordinates are the steps \({\bf n}\mapsto{\bf n}\pm e_i\). Put
\[
 w_i=\frac{\sum_{\bf n}f({\bf n})f({\bf n}+e_i)}{\sum_{\bf n} f({\bf n})^2}.
\]
In the positivity test, use magnitudes \(f({\bf n})\) and phases linear in the coordinates \({\bf n}\), choosing the increment on axis \(i\) to put its coefficient on the negative real axis. All nonzero off-diagonals now contribute \(-2|a_{g_i}|\) times their weighted correlations, so
\[
                              \sum_i w_i |a_{g_i}|\ \le\ \frac14.          \tag{1}
\]
This lemma works with a nonrectangular support and does not require its exact spectrum. The weight is a Rayleigh correlation, not a claim of optimal eigenvalue.

## 2. The exact 91,473-vertex slab

Use ordinates numbered \((1,2,3,4,6,9,11,14)\) in the [complete Platt–LMFDB list](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0). The [reliability description](https://www.lmfdb.org/L/1/2e2/4.3/r1/0/0/Reliability) gives interval accuracy and completeness over this range. Put \(c_i=\lfloor10^6 g_i\rfloor\), \(A=29{,}030{,}000\). On \(\{-2,-1,0,1,2\}^8\), define \(S({\bf n})=\sum c_i n_i\), and
\[
     f({\bf n})=(A^2-S({\bf n})^2)_+\prod_{i=1}^8(3-|n_i|).
\]
Put it zero outside the cube. Its support is a rational slab in the actual ordinate direction, with a polynomial taper across the slab and toward the cube boundaries. Each frequency has absolute value \(<29.030016\). The [exact replay](../../04-computation/experiments/grh_chi4_slab_psd_width_20261210.js) audits every non-axis difference vector in \([-4,4]^8\) whose interval can enter \([-58.061,58.061]\); using the certified ordinate intervals of width \(10^{-11}\), it compares 11,047,068 vectors against zero and the listed ordinates. The minimum conservative separation from an unintended ordinate is at least \(52914\cdot10^{-11}\). In particular every support frequency is distinct. The displayed list gives simplicity in this range and its next endpoint \(58.116707\ldots\) is above every tested difference. All correlations in (1) are computed from the integer weights by exact arithmetic. They are approximately
\[
 (0.802798,\ 0.737122,\ 0.682042,\ 0.606121,\ 0.480121,\ 0.309908,\ 0.217404,\ 0.112459).
\]

## 3. A uniform function above the spectral budget

Translate the log probability measure for \(a_\gamma\) to the centered support \([-\log R/2,\log R/2]\); Fourier magnitudes do not change. With the eight ordinates as above the replay proves
\[
 \frac{1}{10000}\sum_i
 (6983,-7370,528,5139,-4183,3098,-2173,681)_i\,\cos(g_i t)
                 \ >\ 0.252
          \quad\left(|t|\le\tfrac12\log(51/20)\right).
\]
Each absolute coefficient is below the corresponding exact \(w_i\). The cosine bound uses outward rational arithmetic at 2,049 grid points, symmetry, and the uniform second-derivative bound \(5000\). Between grid points, the difference from linear interpolation is at most \(5000h^2/8\) for mesh \(h\); the replay uses \(h<1/2048\). Integration against the centered probability measure contradicts (1). The claimed infinitely many positive integer signs follow.

[S193's exact target windows](../../00-navigation/S193.md) suggested keeping a certified finite observation region, not postulating global independence. [S248's oscillator and metagraph spectrum](../../00-navigation/S248.md) suggested using a weighted Rayleigh test rather than another product eigenbasis. [S269's local potentials](../../00-navigation/S269.md) suggested retaining the integer-coordinate taper while the physical height is compressed. This reduces the gap for beta to the proved obstruction 2.55 and constructive upper window 4.34; it says nothing about zeros of other characters or about prime signs without the stated GRH hypothesis.
