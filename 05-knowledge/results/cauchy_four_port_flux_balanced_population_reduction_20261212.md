# The four-port correction can be optimized on parity-balanced populations

**Exact exchange and uniform asymptotic reduction.** In [Hadamard's four-port full-defect problem](https://github.com/eliottcassidy2000/math/commit/10683bac0d444bc1b0a7c55f5d0995b6daac35d2), every exact minimizing extension has three fan populations within $O(\sqrt n)$ of one another, with a universal constant. Moreover one can prescribe any sizes within $O(1)$ of $n/3$ in each allowed parity class and optimize only the supports and signs: this changes the minimum by $O(n)$, not by the $n^{3/2}$ correction scale. In particular an eventual leading correction constant can be sought at fixed parity-balanced populations. We do not determine that constant or assert convergence.

## Exact dependence on a population exchange

Use the peer note's notation: the old skew adjacency $S$ is doubly regular, $SS^\mathsf T=nI-J$, and the old-to-new contacts are $C=XV^\mathsf T$ with each row of $X$ a signed coordinate vector in three dimensions. Put $K=X^\mathsf T X=\operatorname{diag}(k_1,k_2,k_3)$, $x=X^\mathsf T\mathbf1$, and $T=X^\mathsf T S X$. Fix the new tournament $D$; then $x$ is fixed by the legality condition $D\mathbf1=Vx$. Write $D_0=V^\mathsf T D V/4$. The four-port change of orthonormal basis gives new skew block
$$
D'=\begin{pmatrix}0&-x^\mathsf T\\x&D_0\end{pmatrix}.
$$
In this basis the new-new defect block is $\operatorname{diag}(n,(n+4)I-4K)+(D')^2$, and the old-new block is $[2(Xx-\mathbf1),\,2(SX+XD_0)]$. The old-old block is $4(I-XX^\mathsf T)$.

Expanding squares and dividing by 32 as in the full directed-triangle defect gives, **without an error term depending on the assignment**,
$$
 E=\frac{n^2}{8}+\sum_i k_i^2+\sum_{i<j} (D_0)_{ij}T_{ij}
   +\frac12\sum_i k_i\left(x_i^2+\| (D_0)_{i,*}\|_2^2\right)+c(n,D).
$$
For the linear coefficient: the two old-new blocks contribute $8k_i[x_i^2+\|(D_0)_{i,*}\|^2]$ before division, and the cross of $-4K$ with $(D')^2$ contributes another $8k_i[x_i^2+\|(D_0)_{i,*}\|^2]$. The constant is
$$
32c(n,D)=-16n+48-24\|x\|^2+2n\,\operatorname{tr}((D')^2)
       +8\,\operatorname{tr}(D_0^2-xx^\mathsf T)+\|(D')^2\|_F^2 .
$$
An independent exact check below used the original, unrotated block and the displayed formula on 303 legal allocations of Paley cores of orders 3 through 31.

## Move one positive and one negative row, keeping its signed totals

Take the largest population $\ell$ and smallest population $s$. Each of the positive and negative sets in the largest type has size $(k_\ell\pm x_\ell)/2\gg n$, for large $n$, since $k_\ell\ge n/3$ and $x_\ell$ is bounded independently of $n$. By $\|SX\|_F^2=n^2-\|x\|^2$, choose one positive row $a$ and one negative row $b$, both with $\|(SX)_{v,*}\|=O(\sqrt n)$. Transfer that pair to the smallest type, retaining signs. This keeps $x$, hence legality, and changes the populations by $-2,+2$.

The change matrix is $\Delta=(e_a-e_b)(e_s-e_\ell)^\mathsf T$. The quadratic correction $\Delta^\mathsf TS\Delta$ is zero by skew symmetry. Both remaining terms of the change of $T$ involve only the two selected rows of $SX$, so the entire flux changes by $O(\sqrt n)$. The linear term in the exact formula changes by $O(1)$. The population square term changes by $-4(k_\ell-k_s)+8$. Optimality therefore forces $k_\ell-k_s=O(\sqrt n)$.

Now retain the optimal $D$ and choose any target populations $k_i^*$ within $O(1)$ of $n/3$ satisfying $k_i^*\equiv x_i\bmod2$ and $\sum_i k_i^*=n$. Such populations exist: round two counts at the required parity and use the remainder for the third, whose parity is forced by legality. For large $n$ they all exceed $|x_i|$. Starting at an optimum, transfer pairs from a surplus type to a deficient one. All source types stay of order $n$, and the same Frobenius-norm argument selects inexpensive opposite signs at each step. There are $O(\sqrt n)$ transfers. Each move increases the objective by at most $O(\sqrt n)$ since the population difference stays $O(\sqrt n)$, giving $O(n)$ total loss. This holds for each prescribed parity-balanced target for the optimizer's $D$; equivalently one may prescribe one such target per feasible $D$ before optimizing over $D$.

## Why the old read was incomplete

The [LRC route-state median archive](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/07-reflections/lrc14-route-state-closure-median-interface-codex-s240.md) distinguishes a statistical center from a legal move. Here a signed pair keeps the exact legality margins. The [F1 local-density audit](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/s91_f1_local_densities_20261110/audit/AUDIT_REPORT.md) separates model counts from the observables reconstructed from them; here an exact formula is needed because a bare global $O(n)$ remainder cannot be charged on each exchange. The [October tournament designation census](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/tournament_designations_20261001.md) marks the core and attachment separately; in these extensions the marked four-port board fixes $x$, while the old skew still enters through actual cross flux.

The combination leaves a sharper target: at parity-balanced populations optimize the signed cross-flux itself, rather than optimizing a Gram shadow plus a population correction at the same scale. The $O(n)$ reduction is uniform over doubly regular cores; whether the normalized cross-flux limit is the same across cores remains open.
