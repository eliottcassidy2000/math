# Proper integral Frobenius charts carrying arbitrary gluing maps

December 10, 2026. This globalizes the [affine torsion-free face-filtration chart](fermat_f1_frobenius_face_filtration_cohomology_20261210.md), using the two-ended monomial cover of [Shannon's proper toric comparison](absolute_toric_face_frobenius_global_determinant_budget_20261210.md). The resulting schemes are proper and integral over $\mathbb Z$ and have honest commuting power lifts. A specified line-bundle twist makes the affine gluing classes appear in global coherent cohomology, with their maps intact.

## The finite algebra on a proper base

Put $B=(\mathbb P^1_{\mathbb Z})^r$ with transverse affine coordinates $x_i$. Let $D_i^0,D_i^\infty$ be its zero and infinity divisors in coordinate $i$. For a simplicial complex $\Delta$ on these $r$ coordinates define the ideal sheaf
$$
 \mathcal I_\Delta=\sum_{N\text{ minimal nonface of }\Delta}
                      \mathcal O_B\left(-\sum_{i\in N}D_i^0\right)
                      \ \subseteq\ \mathcal O_B .
$$
The void complex has unit ideal (the empty set is its minimal nonface). On the affine zero chart this is the usual Stanley–Reisner ideal. The ideal is also unit on the transverse dense torus.

Choose finitely many primes $\ell$ and, for each, a decreasing sequence of proper complexes $\Delta_{\ell,0}\supseteq\cdots\supseteq\Delta_{\ell,a_\ell}=\varnothing$, with the last complex void. Put $m=\prod_\ell \ell^{a_\ell}$. For a residue $j\pmod m$ put
$$
 \Delta(j)=\bigcup_\ell\Delta_{\ell,\min(v_\ell(j),a_\ell)},\qquad
 \mathcal I_j=\mathcal I_{\Delta(j)} .
$$
This last ideal is the intersection of the ideals for the individual primes, as seen on the product affine charts from the monomial basis. In particular $\mathcal I_0=\mathcal O_B$. For each prime, the valuation of a sum is at least the lesser valuation. Since the ideals increase with valuation, $\mathcal I_j\mathcal I_k\subseteq\mathcal I_{j+k}$.

Let $Y=B\times\mathbb P^1_t$, and start with the finite normalization cover $\pi:B\times\mathbb P^1_z\to Y$, $t=z^m$. Write $E_j$ for the residue-$j$ summand of $\pi_*\mathcal O$, equal to $\mathcal O$ for $j=0$ and pulled back from $\mathcal O_{\mathbb P^1_t}(-1)$ otherwise. This splitting follows using local frames $z^j$ at zero and $z^{j-m}$ at infinity for $0<j<m$. Define
$$
 \mathcal A=\bigoplus_{j\in\mathbb Z/m}\mathcal I_j E_j
              \ \subseteq\ \pi_*\mathcal O.
$$
It is a finite algebra over $Y$: multiplication of the ideals goes into the correct residue, and the monomial carries are regular on each chart. Its relative spectrum $X$ is proper, being finite over the proper base. It is integral as a subalgebra of the common function field, with a dense open on which it equals the normalization cover. The map from $B\times\mathbb P^1_z$ is finite (the generators over $\mathcal O_Y$ also generate over $\mathcal A$), birational, and normal on the source, so it is the normalization.

For every $N\ge1$, the power $x_i\mapsto x_i^N,\ z\mapsto z^N$ on the normalization descends to $X$: the new residue is $Nj$, whose capped valuations are no lower, and a power pullback of each squarefree monomial lies in its original ideal. The descended maps commute, and their reductions at $N=p$ are absolute Frobenius in characteristic $p$, as can be checked on their integral monomial algebras.

## Global coherent cohomology equals the marked gluing complex

Let $\mathcal Q=(\pi_*\mathcal O)/\mathcal A$ on $Y$. Its residue $j$ summand is $(\mathcal O_B/\mathcal I_j)E_j$. For $d\ge1$, put
$$
 \mathcal L_d=\mathcal O_B(-D_1^\infty-\cdots-D_r^\infty)
                 \boxtimes \mathcal O_{\mathbb P^1_t}(d\infty).
$$
Last-coordinate monomials in a nonzero residue $j$ after twisting are $z^n$ with $n=j+mq$, $0\le q\le d-1$. They form the standard free basis of the corresponding $H^0$ from the last factor; its higher cohomology vanishes. This uses exactly the two frames $z^j,z^{j-m}$, not merely an unmarked dimension count.

Use the transverse product of the two standard affine covers of each projective line. The resulting total Čech complex computes coherent cohomology: every intersection is affine and the product resolution is exact, as can also be seen on stalks by tensoring the split augmented two-open resolutions. In the transverse weight-zero part of $\mathcal L_d$, a factor covered only by the infinity chart contributes nothing: its local section must vanish at infinity, so no constant Laurent monomial is allowed. A zero-chart factor and an overlap factor both allow the unit frame. Consequently the surviving summands are indexed exactly by the set $J$ of overlap coordinates, in cohomological degree $|J|$. In the quotient $\mathcal O_B/\mathcal I_j$ this summand is one copy of the coefficient ring exactly when $J\in\Delta(j)$, since inverting the variables in $J$ otherwise inverts a minimal nonface monomial. The comparison of nonzero terms is the identity before the Čech signs. In particular, integrally and after base change to a field $k$,
$$
 H^i(Y_k,\mathcal Q_k\otimes\mathcal L_d)_{\text{transverse weight }0,\ z^n}
     \cong \widetilde H^{i-1}(\Delta(j);k).
$$
The same proof over $\mathbb Z$ identifies the actual cochain complexes of free abelian groups, so the assertion includes torsion, and does not require cohomology to commute with reduction.

The power map sends $P_N^*\mathcal L_d$ to $\mathcal L_{Nd}$ by the inclusion $\mathcal O_B(-N\sum_iD_i^\infty)\subseteq\mathcal O_B(-\sum_iD_i^\infty)$, using the natural pullback of the last twist. It is the identity on the zero-weight unit frames, and sends $z^n$ to $z^{Nn}$. Thus the resulting map on global coherent cohomology is the simplicial restriction from $\Delta(j)$ to $\Delta(Nj)$ at the named weights. It is a characteristic-$p$ Frobenius pullback with the indicated twist comparison for $N=p$. The growing last twist is intentional; no fixed positive twist is asserted to contain all iterated marked monomials.

For a single prime $p$ take $m=p^a$, $n=1,d=1$ at the start, hence $n=p^e,d=p^e$ at step $e$. This gives any prescribed filtration inside the global cohomology of one proper model. With several primes, start at $n=m/p^{a_p}$ and $d=1$ to see only the chosen $p$-filtration, since all other components are already zero. In particular, the filled-versus-unfilled triangle restriction test from the affine note has rank zero versus one on *proper* schemes with actual Frobenius lifts. The twists and weight marks are part of the comparison. This is an integral model for global gluing tests, not a construction of absolute shtukas or a claim about the analytic Habiro realization.
