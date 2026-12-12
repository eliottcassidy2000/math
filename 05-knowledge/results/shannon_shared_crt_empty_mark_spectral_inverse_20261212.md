# One empty mark and one eigenvalue recover the hidden shared-gate occupancy

[Kaczynski's derivative identity](https://github.com/eliottcassidy2000/math/commit/313eb200bb8a4c1a6c27c1812a45484aa031ebf5) and Euclid's critical-level interval describe the unmarked ambiguity of a symmetric shared-CRT board. Euler identifies the rational aliases with ideal equal-power-sum pairs. They can be resolved without reading a single labeled occupancy: add a definitely empty mark and read the **largest eigenvalue** in that second chart.

## Reconstruction

Use the divided matrix to keep the normalization fixed across charts. For a probability vector $p=(p_1,\ldots,p_D)$, let $v_i=\sqrt{p_i}$, $Q(x)=\prod_{i=1}^D(x-p_i)$, and
$$
L_{D+m}=\operatorname{diag}(p)-\frac{vv^\mathsf T}{D+m}.
$$
This is the restriction to the original $D$ mark positions after appending $m$ empty marks, and it is the normalized symmetric covariance board divided by $D+m$. Zero occupancies among the original marks are permitted. The removed empty positions have eigenvalue zero.

By the rank-one determinant identity and $\sum_i p_i/(x-p_i)=xQ'(x)/Q(x)-D$,
$$
\det(xI-L_{D+m})=\frac{mQ(x)+xQ'(x)}{D+m}.
$$
Apply the identity first away from the roots of $Q$, and then use polynomial equality. For $m=0$ the whole spectrum determines $Q'$ and hence $F(x)=Q(x)-Q(0)$. For any $m>0$, a single eigenvalue $\lambda$ of the restriction gives
$$
Q(0)=-F(\lambda)-\lambda F'(\lambda)/m.
$$
The largest eigenvalue of the full padded board works without identifying the removed zeros: it is strictly positive because $\operatorname{tr}L_{D+m}=1-1/(D+m)>0$. Thus two distinct profiles with the same unpadded spectrum cannot even share an eigenvalue of the padded restrictions. In particular one scalar separates every ideal equal-power-sum alias here.

On a fixed original spectral fiber this recovery is stable: $|Q_p(0)-Q_{\tilde p}(0)|\le (D+m)|\lambda_p-\lambda_{\tilde p}|/m$ for their largest padded eigenvalues. Evaluate the difference of characteristic polynomials at $\lambda_p$ and factor the polynomial for $\tilde p$. All eigenvalues are in $[0,1]$, by $0\preceq L_{D+m}\preceq\operatorname{diag}(p)\preceq I$, so each of the other factors has magnitude at most one. This is stability for the hidden coefficient at fixed original spectrum, not uniform Lipschitz inversion for each root.

## Why uniform mixing in the same alphabet is different

The transformation $p_i\mapsto(1-s)p_i+s/D$ merely makes an affine change of root coordinates. For $s<1$ its occupancy polynomial is $(1-s)^D Q((x-s/D)/(1-s))$, whose derivative is independent of the hidden constant. For $s=1$ the whole board is uniform. No number of such symmetric mixing reads resolves the alias. An added *empty* mark changes the coefficient of the rank-one term without applying the same affine transformation to every root.

## Literal CRT realization

For rational occupancies write $p_w=n_w/\sum n_w$ with nonnegative integer multiplicities. Take one side to have moduli $D R$ and the other $D S$, with $R,S$ coprime and both at least $\max n_w$. At mark $w$, keep exactly the $n_w$ distinct residues $w+D j$ on each side, $0\le j<n_w$. Every cross gcd is $D$ and each side's normalized mass at $w$ is $p_w$.

Now run the marked chart at alphabet $D+m$: replace $D$ by $D+m$ in both moduli and residues and leave the row labels $(w,j)$ unchanged. The new common gcd is $D+m$ and the extra marks are empty. This is a construction of two finite CRT charts, not a canonical map of residue rings, nor an arithmetic positivity theorem.

An integer principal-minor replay checked 8,020 polynomial identities over 2,005 sorted nonnegative integer profiles on 2–7 marks, with total mass 1–15 and 0–3 empty marks. As a sample alias, the polynomials for the unnormalized masses $(6,3,3)$ and $(2,5,5)$ differ only in the constant (−54 versus −50); at one empty mark the corresponding padded characteristic polynomials differ by a nonzero constant.
