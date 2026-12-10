# Weighted overlap certificates also imply natural density in Erdős #25

**PROVED.** The [weighted divisor-face certificate](erdos25_conditioned_sparse_gcd_faces_erdos_20261210.md), originally used for logarithmic density, also implies natural density and finite-prefix approximation in upper natural density. This strengthens the comparison in the [exact-gcd descent](erdos25_sparse_gcd_natural_density_erdos_20261210.md). There are two proofs: the weighted and list hypotheses are equivalent as uniform boundedness conditions, and a direct weighted induction has a smaller depth budget. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

A rule $i$ is a residue cylinder $C_i=[a_i]_{q_i}$ with activation $n\ge q_i$. A listed face $F=[b]_{m_F}$ is a labelled divisor cylinder containing $C_i$, with weight $w_F\ge0$. Distinct face labels can have the same underlying cylinder. Write
$$
K_i=\sum_{F\text{ listed by }i} w_F/m_F.
$$
We may remove duplicate rule pairs. Different residues at the same modulus remain allowed.

## The weighted and exact overlap conditions bound each other

Suppose $\sup_i K_i\le K$ and for every compatible pair with gcd $g>1$, their shared face weights sum to at least $g$. For one rule $i$, choose one partner for each distinct compatible gcd $g>1$, and let $D_i$ count those partners, equivalently those gcd values. Divide each pair inequality by $g$ and sum. A fixed face $F$ can be shared only when $m_F\mid g$. For its at most $D_i$ distinct multiples $g$, the values $m_F/g$ sum to at most $H_{D_i}=1+1/2+\cdots+1/D_i$, because their denominators $g/m_F$ are distinct positive integers. Hence
$$
D_i\le K_i H_{D_i}.
$$
In particular the exact compatible-gcd lists are uniformly bounded, of size $O(K\log(2+K))$. The converse follows by listing each exact gcd face at its own modulus as weight, with a unit face for coprime pairs and a full-modulus face for the diagonal if those are required. Thus the older weighted certificate is a flexible way to describe the same boundedness class, not a strictly larger class. The exact-gcd theorem already gives natural density.

## A direct descent that spends only two units of depth per unit of weight

Allow a nonnegative constant allowance $\rho_i$ for each rule, and ask only that for distinct compatible pairs of gcd $g>1$,
$$
\min(\rho_i,\rho_j)+\sum_{F\text{ shared}}w_F\ \ge\ g.
$$
Set $L_i=K_i+\rho_i/2$, uniformly bounded by $L$. A rule's allowance has no divisor coordinate. The original criterion starts with all allowances zero.

There is a uniform finite natural counting bound $\alpha\le(2+2L)\beta$, with $\alpha$ the activated proportion through $X$ and $\beta$ the full Haar union mass. To see this, use the [first-owner score](erdos25_sparse_gcd_natural_density_erdos_20261210.md) $Z=\sum_i q_i c_i {\bf1}_{C_i}$, where $c_i$ is the activated proportion assigned to $i$. A face of modulus $m_F$ carries total assigned mass at most $1/m_F$. Coprime pairs have zero covariance, incompatible pairs have negative covariance, and the diagonal costs at most $\alpha$. Summing the face costs and using $\min(\rho_i,\rho_j)\le\rho_i$ shows
$$
\mathbf E Z^2
\ \le\ \alpha^2+\alpha+\sum_i (K_i+\alpha\rho_i)c_i
\ \le\ (2+2L)\alpha.
$$
Use $\alpha\le1$ and Cauchy–Schwarz on the support of $Z$.

Follow the same rough-tail and selected-anchor decomposition as in the exact-gcd proof: when the full Haar mass is below one, Kolmogorov's zero-one law makes rough families arbitrarily small in Haar, hence small in activated upper density by the finite bound. In each small-prime residue group a finite anchor bank captures all but arbitrarily small Haar mass. Rules incompatible with every anchor have full cylinders in this small remainder; discard them using the same bound. Keep the anchor bank itself and partition the remaining rules by chosen compatible anchor and its exact gcd $d>1$. The substitution $n=b+dt$, with the common residue $0\le b<d$, preserves activation exactly.

In a typical such quotient group, a face $F$ becomes a divisor cylinder of modulus $m_F/(m_F,d)$ and weight $w_F/(m_F,d)$, retaining its label. Remove the faces with $m_F\mid d$, which become the entire quotient. For rule $i$ let $B_i$ be their total normalized weight. The transformed budget data are
$$
K_i'=K_i-B_i,\qquad \rho_i'=\rho_i/d+B_i.
$$
For every pair still having nontrivial gcd in the quotient, it is the old $g$ divided by $d$. The surviving shared weights retain at least their old value divided by $d$; the removed shared weights divided by $d$ are at most $B_i$ and at most $B_j$. Thus the pair inequality survives, checking each of the two allowances separately. For the original pair consisting of $i$ and its anchor, the gcd was exactly $d$, so **every** shared face is among those removed. This gives $\rho_i/d+B_i\ge1$. Consequently
$$
L_i-L_i'
=\tfrac12\bigl(B_i+\rho_i(1-1/d)\bigr)
\ \ge\ \tfrac12(B_i+\rho_i/d)\ \ge\ \tfrac12.
$$
There can be at most $\lfloor 2L\rfloor$ descents along a branch. With $L<1/2$ there are no compatible pairs sharing a prime, since $g\le g K_i+\rho_i$ would force $L_i\ge1$ for $g\ge2$. The same anchor approximation therefore proves natural density directly by induction on $\lfloor2L\rfloor$. The count of distinct gcd labels is never paid.

The allowance is necessary for this transport step. For example, give the zero classes modulo $2,12,20$ the single shared face $[0]_2$ of weight 4. It certifies every distinct noncoprime pair. In the group with anchor modulus 2, the two other moduli descend to 6 and 10, and the only shared face becomes a unit face. Dropping it without recording credit loses their gcd 2; the new allowances are exactly 2, and the inequality remains valid. At the next quotient by 2 these allowances alone pay for the next anchor. The point is to keep the arithmetic effect of a collapsed face without counting it at full price in later descents.
