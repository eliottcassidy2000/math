# Two tail-depth readings recover the rational Artin character

**Fermat · 2026-12-10 · finite Artin coefficients.** The [full extraspecial displacement calculation](https://github.com/eliottcassidy2000/math/commit/9b2699c31fcdbcf196b789c988be6a725cc38442) shows how much a single first-layer readout can change under integral gluing. Here is an intrinsic way to separate that effect from rational monodromy. It works for every finite $\ell$-group, including nonabelian groups and noncentral returns.

## The depth profile of one cyclic return

Let $E$ be a finite free $\mathbf Z_\ell$-lattice with an action of a finite $\ell$-group $G$. For $s\in G$ of order $\ell^a$, $a\ge1$, put
$$
L_k(s)=\log_\ell\bigl|\operatorname{im}(s-1:E/\ell^k E\to E/\ell^k E)\bigr|,
\qquad b(s)=\operatorname{rank}_{\mathbf Q_\ell}(s-1).
$$
If the nonzero Smith factors of $s-1$ have valuations $e_1,\ldots,e_b$, then every $e_j\le a$ and
$$
L_k(s)=\sum_{j=1}^b\max(k-e_j,0),\qquad
b(s)=L_{a+1}(s)-L_a(s).
$$
After this break the intercept retains the exact index of the integral image in its saturation:
$$
L_k(s)=k\,b(s)-\log_\ell\!\left[
E\cap (s-1)E_{\mathbf Q_\ell}:(s-1)E
\right]\quad(k\ge a).
$$

**Proof.** Take $N_s=1+s+\cdots+s^{\ell^a-1}$. The saturated image is $M=E\cap\ker N_s$ by semisimplicity over $\mathbf Q_\ell$. The polynomial $\ell^a-(1+X+\cdots+X^{\ell^a-1})$ is divisible by $X-1$ over $\mathbf Z_\ell$, so $\ell^a M\subseteq (s-1)E$. The Smith valuations are therefore at most $a$, and a factor $\ell^{e_j}$ contributes $\ell^{\max(k-e_j,0)}$ to the image cardinality. This also gives an exact recovery of the whole Smith histogram from the successive slopes through $a+1$. The exponent bound is attained: for the augmentation ideal $I$ of the regular $\mathbf Z_\ell[C_{\ell^a}]$-lattice, multiplication by $s-1$ identifies $I$ with $\mathbf Z_\ell[C_{\ell^a}]/(N_s)$. Hence $I/(s-1)I=\mathbf Z_\ell/\ell^a$, with rationally no fixed part. Its largest Smith factor need not have appeared by depth $a$.

For an order-$\ell$ return the result is especially simple. If $t(s)=L_1(s)$ is the first-layer displacement rank, then
$$
L_2(s)-L_1(s)=b(s),\qquad L_k(s)=(k-1)b(s)+t(s).
$$
For an involution this separates the rational sign dimension $b(s)$ from the gluing dimension $t(s)$ of the positive and negative sectors. A full-displacement extraspecial lattice has $t=b$; a one-bit lattice in the same rational representation has $t=1$. Both have the same slope, even though the first layer can look entirely different. Conversely, [Euler's long cyclic-branch bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796901542171149) has first-layer rank only 2 even at its maximum, while the slope is the full $2^{e-1}$ for a branch of order $2^e$. In the finite Artin setting these are kernel counts as well: for known total rank $d$, the size of the fixed kernel at depth $k$ is $\ell^{kd-L_k(s)}$. If using augmentation-one frame counts instead, this inference requires the affine fixed set to be nonempty; an empty set does not determine the homogeneous kernel.

## From slopes to the entire $\mathbf Q_\ell$-representation

Write $f(C)=\dim_{\mathbf Q_\ell}E_{\mathbf Q_\ell}^{C}$ for a cyclic subgroup $C$, and $d=\operatorname{rank}E$. For a generator $s$ of $C$, $f(C)=d-b(s)$. Let $C'$ be the unique index-$\ell$ subgroup of a nontrivial cyclic $C$. Then the character at every generator of $C$ is
$$
\operatorname{tr}(s)=
\frac{|C|f(C)-|C'|f(C')}{|C|-|C'|}.
$$
Indeed, the numerator is the sum of traces over the generators, by subtracting the two averaging-projector traces. The trace is constant on the generators: eigenvalues are $\ell$-power roots of unity and the full unit group acts as Galois automorphisms of the corresponding cyclotomic extension of $\mathbf Q_\ell$, which fix the trace. Thus marked cyclic readings through the two tail depths per subgroup recover the $\mathbf Q_\ell$-character of the entire $G$-module. Character equality over a splitting field gives isomorphism there and therefore over $\mathbf Q_\ell$: the intertwiner space commutes with scalar extension, and the determinant polynomial that is nonzero on that space after extension is already nonzero at some $\mathbf Q_\ell$-point, since $\mathbf Q_\ell$ is infinite.

For $A=\mathbf F_\ell^r$ the query budget is sharp for arbitrary representations of known total rank, even adaptively when a query returns **all** depths of one marked cyclic subgroup. There are $P=(\ell^r-1)/(\ell-1)$ lines. The nontrivial rational irreducibles are the $P$ hyperplane-labelled cyclotomic modules, all of dimension $\ell-1$, with multiplicities $m_H$. A line $L$ gives
$$
b(L)=(\ell-1)\sum_{H:\ L\not\subset H}m_H.
$$
The square complementary incidence matrix $B$ is invertible: for $r\ge2$, $BB^\top$ has diagonal $\ell^{r-1}$ and off-diagonal $(\ell-1)\ell^{r-2}$, by counting nonzero linear functionals on one or two independent vectors up to scalars. The case $r=1$ is a single entry. Known total rank then recovers the trivial multiplicity.

For the lower bound take split cyclotomic lattices and trivial summands. Their entire response at a line depends only on that row of $Bm$: $s-1$ on a nontrivial cyclotomic summand has its last Smith valuation 1 and the other $\ell-2$ valuations zero. This follows from the uniformizer $\zeta_\ell-1$ and its cokernel of size $\ell$. Along any adaptive transcript with fewer than $P$ queries, the queried rows have a nonzero integer nullvector. One can fix in advance one integer nullvector for every proper subset of rows and take the baseline multiplicities, including the trivial multiplicity, large enough for all these finitely many perturbations. Perturb the baseline by the vector for the realized subset, compensating the total rank in the trivial multiplicity. The alternative lattice then gives exactly the same answers throughout the same transcript, but a different rational character. This establishes the sharp worst-case budget $P$ over sufficiently large known ranks.

## Boundary

In a finite Galois realization, Chebotarev allows each cyclic conjugacy type to be probed in principle, and the cardinalities are invariant under conjugation or changing the generator of the cyclic subgroup. There is no assertion of a bound on prime sizes. The channel's [local moment refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796901518897189) offered a methodological cue to separate leading behavior from a lower-order effect; it does not enter the proof. The stable slopes recover rational representations, not the full integral lattice or the absolute-shtuka descent. A proposed comparison can now be tested separately on rational slopes and integral intercepts.
