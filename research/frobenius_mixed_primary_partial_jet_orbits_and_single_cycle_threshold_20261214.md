# Partial normal-frame jets in mixed degree: exact packets and single-cycle thresholds

This combines the [prime-power jet edit budgets](https://github.com/eliottcassidy2000/math/blob/62560822b99a794a166e7c31348e8c0bbd5aab1c/research/projective_frobenius_partial_normal_basis_jet_exact_edit_budget_20261214.md), the [normal-basis gcd strata](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) and [trace-normalized single-cycle comparison](https://github.com/eliottcassidy2000/math/blob/d82946e54b4f48f5e83593b9e6a5d5f57a0efc6a/research/frobenius_trace_normalized_basis_blind_strata_and_single_cycle_classification.md). In mixed degree one does **not** multiply the extra Frobenius factors independently: the same shift must act in every primary component, so its surviving orders enter by an lcm.

Factor \(z^D-1=\prod_i P_i^{E_i}\) over \(\mathbb F_q\), \(q=p^f\), and write \(f_i=\deg P_i\), \(Q_i=q^{f_i}\). A coordinate with nonzero \(i\)-component of valuation \(E_i-j_i\) has height \(j_i\). Ignore zero components. Keep jet precision \(k_i\) independently at each primary factor: \(k_i=0\) allows all local units, while \(k_i\ge1\) allows only units congruent to 1 mod \(P_i^{k_i}\). Finally require Frobenius invariance. Let \(r_i\) be the multiplicative order of \(z\bmod P_i\), let \(b(j)=\lceil\log_p j\rceil\) for \(j\ge1\), and define
\[
 u_i=\begin{cases}
 (Q_i-1)Q_i^{j_i-1},&k_i=0,\\
 Q_i^{(j_i-k_i)_+},&k_i\ge1 .
 \end{cases}
\]
The exact packet size and exact length of every individual Frobenius cycle in it are, respectively,
\[
 \boxed{\quad \left(\prod_i u_i\right)
   \operatorname{lcm}_{i:k_i\ge1}\left(r_i p^{b(\min(j_i,k_i))}\right),
 \qquad \operatorname{lcm}_i\left(r_i p^{b(j_i)}\right).\quad}
\]
The empty lcm is 1. Thus dividing the displayed quantities counts how many individual Frobenius necklaces this frame quotient forces us to bundle.

**Proof.** Truncate a nonzero component at height \(j_i\), where its unit coordinate is free. CRT independence gives the product \(\prod u_i\) for the marked basis changes. Frobenius then acts on the quotient packets by the *one common* multiplication by \(z\). The order of that element modulo \(P_i^j\) is \(r_i p^{b(j)}\): \(z^{r_i}-1\) has simple \(P_i\)-valuation since \(p\nmid r_i\), and taking \(p\)-powers gives precisely the needed multiplicity. An unmarked component contributes nothing on the quotient; a marked one truncates to level \(\min(j_i,k_i)\). Taking the lcm in the quotient and multiplying by the uniform initial packet size proves the formula.

## Exactly when a packet can be a single cycle

Split the test into two independent conditions.

1. **Tame condition.** Every wholly unmarked nonzero factor must be primitive (\(r_i=Q_i-1\)). Their \(r_i\)'s must be pairwise coprime and each must be coprime to the combined lcm of the marked \(r_i\)'s. This is exactly when the product of the unmarked tame unit counts, times the marked lcm, equals the full tame lcm.
2. **Principal condition.** Write \(\ell_i=1\) for unmarked factors, otherwise \(\ell_i=\min(j_i,k_i)\). If all \(j_i=\ell_i\), this condition holds. Otherwise precisely one factor \(\beta\) may have \(\ell_\beta<j_\beta\). It must be linear over a prime base field (\(f f_\beta=1\)), and its missing levels must be a single jump \(p^s\to p^s+1\) of \(b\), or the exceptional two-step jump \(1\to3\) at \(p=2\). Every other factor must have \(b(j_i)\le b(\ell_\beta)\).

For the second assertion, put \(b_*=\max_i b(j_i)\), \(b'=\max_i b(\ell_i)\), and \(U=\sum_i f f_i(j_i-\ell_i)\). The equality required is \(U=b_*-b'\). If \(U>0\), any index \(\beta\) attaining \(b_*\) must have a missing level. At such an index,
\[
 b_*-b'\ \le\ b(j_\beta)-b(\ell_\beta)\
 \le\ j_\beta-\ell_\beta\
 \le\ f f_\beta(j_\beta-\ell_\beta)\ \le\ U.
\]
Equality throughout forces exactly one deficit, weight one, and an increase at every omitted step. The jumps of the ceiling logarithm occur just after a power of \(p\); the only consecutive pair of jump steps is \(1\to2\to3\) in characteristic two. Conversely those conditions give equality in the display. The complete tame/principal conditions are both necessary and sufficient, since they compare coprime factors of the same two orders.

In particular, when all residue-field factors are marked, the minimal precision to isolate one cycle is to mark every active factor to its height, **unless a unique linear prime-field factor supplies the top jump and all other factors stay below its retained \(p\)-clock**. This recovers the trace-one obstruction at a full height \(p^v\) (the only full-height exception is binary height two), and also detects near-top trace-zero exceptions. For example at \(q=2,D=12\), use height 3 in \(z-1\) and height 1 in the primitive quadratic \(z^2+z+1\); keep just the first linear coefficient and leave the quadratic wholly unmarked. Its four-element principal packet and three-element tame packet are one twelve-cycle, since 4 and 3 have coprime periods. At the same linear precision a trace-one point has linear height 4, which cannot give this single-cycle behavior.

As finite dictionaries, the [Collatz mod-27 clock](https://github.com/eliottcassidy2000/math/blob/cb0bce5556561d0ee35af2615ba93dd8c8f4e979/05-knowledge/results/fermat_collatz27_moore_pythagorean_elliptic_binary_clock_20261212.md), the [11-square octic's marked local piece](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/square11_octic_langlands_collatz_20261006.md) and the [aliquot clock/rank budget](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/aliquot_20_41_42_equivariant_comparison_and_rank_budget_20261209.md) each separate a simultaneous cycle length from independent count budgets. Here their separation is exact: product over independent basis changes, lcm for the common transport.
