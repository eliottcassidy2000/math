# Cyclic power reads separate carry from commutators before transfer depth

The [stable transfer decomposition](./euclid-stationary-central-kernel-transfer-canonical-splitting.md) reads carry once the coefficient depth reaches v_p(|H|). For abelian p-primary H, cyclic powers separate the registers earlier, already around the **exponent** of H rather than its order. At the one exceptional depth there is a precisely quadratic correction.

Write $H=\bigoplus_i C_{p^{a_i}}$, $e=\max_i a_i$, $r\ge e$, and take any central extension of H by $N=\mathbf Z/p^r$. For $g$ of order $p^s$, define the cyclic power read
$
 \chi(g)=\frac{\widetilde g^{\,p^s}}{p^s}\pmod{\mathbf Z}
   \quad\text{in }\mathbf Z[1/p]/\mathbf Z.
$
Here the numerator is in N, reduced modulo $p^s$ before division, and $\chi(1)=0$. Another lift adds a multiple of $p^s$, so the read is intrinsic.

**Exact rule.** For odd p this is a character at every r>=e. For p=2 it is a character at every r>e. At p=2 and r=e, let x_i be the coordinate lifts and $P_i=x_i^{2^{a_i}}$ the individual power marks. Write $c_{ij}\in N$ for their commutator marks. If $g=\sum t_i g_i$, then
$
 \chi(g)=\sum_i \frac{t_iP_i}{2^{a_i}}
    +\frac12\sum_{i<j:\ a_i=a_j=e}
           (t_i\bmod2)(t_j\bmod2)(c_{ij}\bmod2)
       \pmod{\mathbf Z}.
$
In particular the exponent-depth read is linear exactly when every top-top commutator is even. It is automatically linear for **all** extensions exactly when there is at most one top-length factor. For a top block of rank k, the polar form of the critical-depth read is the alternating matrix of the $\binom k2$ commutator bits.

## Proof

The extension is class at most two. The power of a product of coordinate lifts is the sum of individual powers and the pairwise commutators times $\binom{p^s}{2}$, with coefficients $t_i t_j$; commutator signs depend on the convention and do not affect the dyadic term. Since $p^{a_i}\mid t_i p^s$, dividing the individual contribution by $p^s$ gives $t_iP_i/p^{a_i}$ whether $s$ is larger or smaller than $a_i$. Changing the representative of $P_i$ changes that value only by an integer.

For odd p the binomial coefficient is divisible by $p^s$, so all commutators vanish in the read. For p=2 its valuation is $s-1$, and only the parity of the weighted commutator can contribute. A commutator on slots i,j is killed by $2^{\min(a_i,a_j)}$, so in N it is divisible by $2^{r-\min(a_i,a_j)}$. Hence only pairs of longest slots at exactly r=e can contribute. If their coefficients are both odd then $g$ has order $2^e$, and the correction is one half. Each top-pair bit occurs independently: a bilinear cocycle $t_i u_j$ valued in $\mathbf Z/2^e$ inserts that one commutator and does not alter any coordinate lift's power.

In the linear regimes the map from extension classes to characters splits the carry subgroup canonically: cyclic carry classes map identically to their characters, and vanishing on generators is equivalent to every $P_i=0$ modulo $p^{a_i}$. The complementary readout is the alternating commutator pairing. At the critical dyadic depth the *generator* carry marks are still exact, but the sum prescription for reconstructing other reads has a quadratic defect. After the individual generator reads, the $\binom k2$ pair-sum reads recover all critical-depth commutator bits, and no smaller number of additional cyclic reads suffices in the worst case: each contributes at most one linear bit about the independent polar entries. One deeper depth suppresses all of that correction. It does not suppress the actual commutator pairing as a marked invariant.

As a check I replayed 9,506 cyclic powers in finite central extensions with all power marks zero, ranging over every commutator assignment for types (2,2), (1,2,2), (2,2,2) at p=2 and (1,2) at p=3, at depths e and e+1. Thus for $C_{2^e}^k$, e+1 suffices uniformly even when transfer based on the full group order would wait until ke. This is a marked cohomology read and not an ordinary Aut recurrence.
