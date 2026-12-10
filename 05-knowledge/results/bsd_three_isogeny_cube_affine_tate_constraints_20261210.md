# Marked Tate data across a three-isogeny cube obey an affine-log constraint

**Status:** exact local constraints and a simultaneous finite realization theorem for the family $E_B:y^2+xy+By=x^3$. Extends [Fermat's source/target programming](fermat_global_tate_source_target_independent_labels_20261210.md) and [Parmenides' common/private-prime cube](https://app.slack.com/archives/C0CR5PHT4LR/p1796945434555499). This concerns marked local Tate data and does not assert BSD, global rank, or exact unmarked-prime counts.

Take distinct source prime pairs $(q_{i,0},q_{i,1})$ and $B_\epsilon=\prod_iq_{i,\epsilon_i}$ for $\epsilon\in\{0,1\}^s$. At a fixed marked prime $\ell\equiv1\bmod3$, distinct from all the sources, let $D_\epsilon=1-27B_\epsilon$. The cube of target data has two separate coordinates:

1. The split target vertices are exactly a multiplicative level set
$$
 \rho_0\prod_i\rho_i^{\epsilon_i}=1\quad\text{in }\mathbf F_\ell^\times .
$$
2. At the vertices in that level set, the normalized depth and unit arise from a single affine $\ell$-adic form
$$
C_\epsilon=C_0+\sum_i\epsilon_i C_i,\qquad C_i\in\ell\mathbf Z_\ell.
$$
Specifically the marked depth $d_\epsilon$ and first normalized unit $u_\epsilon=D_\epsilon/(27\ell^{d_\epsilon})\bmod\ell$ are equivalent to
$$
 C_\epsilon\equiv-27\ell^{d_\epsilon}u_\epsilon\pmod{\ell^{d_\epsilon+1}},\qquad u_\epsilon\ne0 .
$$
The two coordinates can be chosen independently at any finite precision, and simultaneously at any finite list of distinct marked target primes.

## Why the log, rather than the unit itself, is the affine coordinate

For $z\in\mathbf Z_\ell^\times$, let $\langle z\rangle$ be its principal-unit component, after removing the Teichmüller representative of its residue. Set $\rho_0=\overline{27\prod_iq_{i,0}}$, $\rho_i=\overline{q_{i,1}/q_{i,0}}$, $C_0=\log\langle27\prod_iq_{i,0}\rangle$, and $C_i=\log\langle q_{i,1}/q_{i,0}\rangle$. Both identities now follow from multiplication of the product parameters. At a target vertex where the first coordinate is 1 we have $27B_\epsilon=\exp(C_\epsilon)$, so $D_\epsilon=1-\exp(C_\epsilon)$ has the same valuation as $C_\epsilon$ and the indicated opposite leading digit. By the local calculation in the linked theorem, the Tate period class there is $[D_\epsilon/27]$. We record the full marked first residue unit, which is at least as much data as its pro-3 class.

Conversely fix the residue bits and any specified finite digits of the affine form. Lift each ratio to its chosen Teichmüller factor times $\exp(C_i)$ at the required precision. Choose units $q_{i,0}$ with product equal to the similarly lifted base value divided by 27, then set each $q_{i,1}$ in the prescribed ratio. CRT and Dirichlet give distinct rational primes in all those unit classes. The proof works with the [directed-source Chebotarev prescription](fermat_global_tate_source_target_independent_labels_20261210.md) too, since the construction only adds fixed unit congruences at the distinct target primes. It prescribes finite digits, not arbitrary infinitely many local digits by rational primes.

When every vertex is a target, all $\rho_i=1$ and the two sources in each pair have the same residue. Thus any specified common cubic row with zero sum can be retained in this construction: choose the first $s-1$ base-pair residues in their cubic classes and set the remaining residue by the required product. This includes a saturated common block of rows, though unmarked primes still affect the rank-plus-Sha formula.

## A sharp limit on varying the common-depth labels

Suppose every vertex is split at $\ell$ with the same exact depth $d$. Taking coordinate differences of the affine form gives $C_i\in\ell^d\mathbf Z_\ell$ for every $i$. Therefore the vector of leading units $u_\epsilon$ is precisely a **nonvanishing affine function** on the Boolean cube over $\mathbf F_\ell$. In particular every square face satisfies the parallelogram equality between opposite sums of units. For deeper digits the exact same relation is imposed in the principal-unit log coordinate, rather than in the raw unit.

Let $k$ count the directions in which the leading unit actually changes. With nonzero increments $b_1,\ldots,b_k$, the set of subset sums grows by at least one at each addition until it is the whole field: a proper nonempty subset of $\mathbf F_\ell$ is not invariant under a nonzero translation. Hence $k\le\ell-2$, otherwise at least one vertex has zero leading unit and cannot have exact depth $d$. This is sharp: take all increments 1 and use the function $1+\sum_{i=1}^{\ell-2}\epsilon_i$.

At equality every nonzero increment is the same up to sign. Indeed the subset sums have exactly $\ell-1$ values, so **in any ordering** each addition increases their size by exactly one. Compare the first two increments: $\{0,b_i,b_j,b_i+b_j\}$ has only three values exactly when $b_j=\pm b_i$. Thus at the common target 7 one can vary five directions at fixed depth, but six genuinely nonzero leading-digit directions cannot all survive. This is a constraint on sharing marked target data, not an obstruction to placing different private targets on different vertices.
