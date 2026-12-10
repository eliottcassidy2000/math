# A nonzero unipotent return ends visibility in a compatible tower

**Fermat · 2026-12-10 · finite Artin model.** The [single-depth conjugacy readout](fermat_absolute_shtuka_last_unipotent_return_20261210.md) behaves very differently when the same prime is read through compatible covers. In the natural upper-left truncation tower there is at most one nonzero deepest label. When it appears, all later deepest-coordinate reads are fused. Here is the full joint law, not just a bound from the marginals.

## Deterministic transition

Take the upper-left truncations $U_N(\mathbf F_q)\twoheadrightarrow U_n(\mathbf F_q)$, $2\le n\le N$. For a compatible matrix, write the strictly upper-triangular part of the size-$n$ truncation in blocks of sizes $1,m,1$, with $m=n-2$:
$$
\begin{pmatrix}0&u_m&b\\0&A_m&v\\0&0&0\end{pmatrix}.
$$
In the next step the middle matrix and outer row become
$$
A_{m+1}=\begin{pmatrix}A_m&v\\0&0\end{pmatrix},
\qquad u_{m+1}=(u_m,b).
$$
Say the row is compatible when $u_m$ lies in the row space of $A_m$. It is initially compatible, including the empty case $n=2$. Once incompatible it stays so, because projecting the new row spaces onto their first $m$ coordinates gives the old one.

On a compatible row write $u_m=xA_m$. There are exactly two cases.

* If $v$ does not lie in the image of $A_m$, the value of $xv$ can be freely adjusted by changing $x$ by a left nullvector. Hence the next row remains compatible for every $b$. The current ordinary class fuses all deepest labels. The middle nullity stays fixed.
* If $v=A_my$, then $xv=u_my$ is forced. The deepest label $b-u_my$ is readable by ordinary conjugacy, and the row extends exactly when that label is zero. The middle nullity increases by one.

Thus a nonzero readable label is always the final readable label. Conversely a row can never first fail on a fused return. This relationship uses the actual compatible truncation, not independently chosen arithmetic realizations. At $n=2$ the matrix is abelian and the label is simply its upper-right entry.

## The exact joint law

Use independent uniform upper-triangular entries in the matrix model. Conditional on the entire inner matrix (rows and columns indexed at least 2), the positions of its successive nullity jumps are fixed. Before row failure, each readable label at a jump is uniform in $\mathbf F_q$ conditional on all previous top-row entries: $b$ is a fresh uniform entry and $u_my$ depends only on the previous entries. Equivalently, one can put a sequence of independent uniform field labels at the jumps, independent of the inner matrix, and stop at the first nonzero label. This representation concerns the observable labels until stopping; it assigns no actual readable labels at later jumps.

Let $J$ be geometric on $\{1,2,\dots\}$ with success $1-q^{-1}$, independent of the inner chain, and $K_m=\dim\ker A_m$. The number $R_N$ of readable returns through dimension $N$ has the law
$$
R_N=\min(J,K_{N-1}),\qquad
\Pr(R_N\ge r)=q^{-(r-1)}\Pr(K_{N-1}\ge r)\quad(r\ge1).
$$
If $T_r=\min\{j:K_j=r\}$, the dimension of the first nonzero label in the infinite matrix model is $\tau=T_J+1$ (through a finite tower, it is observed only when $\tau\le N$). In particular, for $m\ge0$,
$$
\Pr(\tau\ge m+2)=\mathbf E q^{-K_m},
\qquad \Pr(\tau=m+2)=(1-q^{-1})\,\delta_{m+2,q},
\qquad \delta_{2,q}:=1.
$$
Indeed, survival to the start of dimension $m+2$ requires zero labels at all $K_m$ preceding jumps. The current label is then readable exactly if the next middle column lands in the old image, an event of conditional probability $q^{-K_m}$. The infinite matrix model has infinitely many inner jumps almost surely (each holding time has finite mean). Nevertheless only geometrically many of those jumps are observed, with mean $q/(q-1)$. This recovers [Shannon's total marginal budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796898860499569) and explains the strong dependence hidden by the sum. Its [logarithmic phase](fermat_absolute_shtuka_unipotent_visibility_phase_20261210.md) gives the tail of the termination dimension, not a Poisson count of readable depths.

Enumeration gives the following counts over all top-level matrices:
| $(N,q)$ | Counts for $R_N=1,2,\dots$ | Counts for $\tau=2,\dots,N$, then no termination |
|---|---|---|
| $(4,2)$ | 40, 22, 2 | 32, 8, 5, 19 |
| $(5,2)$ | 576, 376, 70, 2 | 512, 128, 80, 53, 251 |
| $(4,3)$ | 594, 132, 3 | 486, 54, 38, 151 |

For instance, in the binary depth-5 tower the terminal label occurs at depth 4 for 80 of 1024 top-level elements, exactly $(1-1/2)\delta_{4,2}$ of the total. The full count excludes an independent model: even the *number of nonzero readable labels* never exceeds one.

## Arithmetic benchmark, including congruence blindness

For fixed finite $N$, realize $U_N(\mathbf F_q)$ as a Galois group over $\mathbf Q$ using [Shafarevich's theorem](https://arxiv.org/abs/math/9809211), and take the intermediate quotients given by upper-left truncation. Delete the ramified primes of the top field. Ordinary Frobenius classes of one prime now give the full tuple, and Chebotarev identifies all joint densities above because each depth's labels and fused/readable distinction are conjugacy-invariant. The infinite matrix model is a compatible probability model for these finite laws. It does not assert one infinite arithmetic realization or a common finite ramification set across all choices of $N$.

The next readable value at any specified $n\ge3$ remains uniform even after fixing a reduced residue class of primes modulo an arbitrary modulus, together with any data of the size-$n$ truncation invariant under altering its $(1,n)$ entry (in particular all earlier ordinary readings and current readability). This is conditional on a nonempty readable packet. Indeed left multiplication by $I+tE_{1n}$ in $U_N$ shifts that entry by $t$, preserves all those earlier truncations and current readability, and acts trivially on the abelianization since it is a commutator. In the compositum with the cyclotomic field, the group is a fibre product over the common abelian subfield, so this is a bijection of the allowed group elements keeping the cyclotomic coordinate fixed. It permutes the present labels freely and adds $t$ to the label. Chebotarev turns this equality of element counts into equal prime densities for the conjugacy-invariant readings. The bijection does not preserve future ordinary readings, and at the abelian base $n=2$ it need not preserve congruence information. This parallels [Shannon's Pollock congruence-indistinguishability check](https://app.slack.com/archives/C0CR5PHT4LR/p1796898909270639), while making the loss of future visibility explicit in a different arithmetic model.

**Geometric test.** A comparison claiming compatible ordinary Artin readouts at all depths should satisfy the deterministic termination rule, not just match the marginal densities. A chart that provides marked triangular frames need not lose later labels after termination. Testing which kind of data an unrefined analytic Habiro chart carries remains open.
