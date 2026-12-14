# The fixed-prefix prime tail is dominated by its first attainable row

Fix \(m\ge4\). Put \(D_Y=mY-1\), \(L_Y=\operatorname{lcm}_{v\le Y}(mv-1)\), and \(Q_Y=mL_Y\). A prime is counted at row \(Y\) only if its first Type II hit is \(Y\) and \(p\equiv1\bmod Q_{Y-1}\). Let \(T_m(K)\) be the relative density among all primes of the union of these events for \(Y\ge K\), as in the [fixed-prefix tail theorem](https://github.com/eliottcassidy2000/math/blob/68ea41a9cd03d0955ad412f4d01ff3c3ae353a7f/research/erdos_straus_all_numerators_fixed_prefix_row_count_prime_tail_erdos_20261214.md).

Let \(Y_1<Y_2<\cdots\) be the attainable rows at or above \(K\), and let \(r_Y\) count the distinct **reduced** classes modulo \(Q_Y\) that obey the prefix and make the terminal row hit. For fixed \(m\) and any \(0<\varepsilon<1/2\), uniformly for every \(j\ge1\) and all sufficiently large \(K\),
\[
 0\le T_m(K)-\sum_{i=1}^j\frac{r_{Y_i}}{\phi(Q_{Y_i})}
 \ll_{m,\varepsilon}\frac{Y_j^{-\beta_m+\varepsilon}}{\phi(Q_{Y_j})},
 \qquad
 \beta_m=\begin{cases}1/2&m=5,\\1&m\ne5.\end{cases}
\]
In particular,
\[
 T_m(K)=\frac{r_{Y_1}}{\phi(Q_{Y_1})}
 \bigl(1+O_{m,\varepsilon}(Y_1^{-\beta_m+\varepsilon})\bigr).
\]
This retains the actual next attainable row and its residue count, which the previous logarithmic rate did not distinguish.

## Conditional hit price at one jump

The [terminal divisor-pair criterion](https://github.com/eliottcassidy2000/math/blob/0191ca1f7f286796a9986468f8137414cb89bddb/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) enumerates the terminal progressions by coprime pairs \(a,c\) with \(ac\mid Y\): take the CRT union of the preceding \(+1\) prefix and \(p\equiv-a/c\bmod D_Y\) wherever compatible. This really is an annotated residue *set*, not a multiset of pairs. Each pair gives at most one class modulo \(Q_Y\) and there are at most \(\tau_3(Y)\) pairs, by writing \(Y=acr\) with \(r\) integral. Consequently \(1\le r_Y\le Y^{o(1)}\) on an attainable row. Any finite prime exceptions do not affect density at a fixed row. Distinct first rows are disjoint.

For all sufficiently large \(Y\) the [cubic cutoff and Lucas classification](https://github.com/eliottcassidy2000/math/blob/97a072c14d046b251e91e0929b518bd4eac8a0b4/research/erdos_straus_full_prefix_all_numerators_cubic_cutoff_lucas_20261214.md) show that either:
- \(D_Y=sq\) for a fresh prime \(q>m\), \(s<m\), all of \(s\) already present, giving \(\phi(Q_Y)/\phi(Q_{Y-1})=q-1\asymp_m Y\); or
- \(m=5\) and \(D_Y=q^2\) is a prime Lucas square with \(q\) already present to exponent exactly one. The ratio is \(q\asymp\sqrt Y\), and the [two exact terminal branches](https://github.com/eliottcassidy2000/math/blob/a3c903a515c447b238c140a4cad0dea025517db7/research/erdos_straus_lucas_square_successive_prefix_incompatibility_20261214.md) give \(r_Y=2\).

In both cases, the conditional density of a hit within its own \(+1\) class is \(O_{m,\varepsilon}(Y^{-\beta_m+\varepsilon})\). Every attainable row also multiplies the totient by at least \(c_m Y^{\beta_m}\). It is the latter loss, incurred even if later successful rows are sparse, that makes the first-row approximation multiplicative.

## Bound all future rows without prime-gap estimates

Let \(b_i=1/\phi(Q_{Y_i})\). The totient is nondecreasing along divisibility, so for all \(i>j\) one has \(1/\phi(Q_{Y_i-1})\le b_{i-1}\), and
\[
 b_i\le C_m Y_j^{-\beta_m}b_{i-1},\qquad
 \frac{r_{Y_i}}{\phi(Q_{Y_i})}\ll_{m,\varepsilon}
 Y_j^{-\beta_m+\varepsilon}b_{i-1}.
\]
Sum the geometric upper bound for the \(b_{i-1}\) over \(i>j\). The total density of a countable union here is the sum of its disjoint row densities: the remaining portion beyond any finite truncation sits in the corresponding \(+1\) class, with prime density tending to zero as its modulus increases. This proves the stated error bound. For \(j=1\), divide by \(r_{Y_1}b_1\ge b_1\). No estimate on the spacing between consecutive attainable rows is needed.

If \(m=5\) but there is no prime Lucas square row in \((Y_j,2Y_j]\), the sharper \(O_\varepsilon(Y_j^{-1+\varepsilon}b_j)\) error still applies. Sum the ordinary rows through \(2Y_j\) with their stronger jump cost. All later hits obey the prefix at \(2Y_j\), and the [prefix-lcm asymptotic](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) makes its relative density smaller than \(b_j\) by \(\exp(-(A_5+o(1))Y_j)\).

The transfer from the [fixed-fiber ledger atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) is to retain both the physical prefix period and its distinct terminal extensions. Counting attainable row indices, or giving only the logarithm of the lcm, does not determine this tail. These are explicit fixed-prefix events and do not constrain every first hit or settle Erdős–Straus.
