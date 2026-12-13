# Marked tensor networks: digit loss is local, and support can make it smaller

**Proved, finite and local.** This extends the [single-seam Newton calculation](https://github.com/eliottcassidy2000/math/blob/d557d3f05381a79f1062164272cf0c5bad6af0b5/research/fermat_cyclotomic_seam_digit_loss_20261213.md). It supplies no uniform complex spectral certificate and no cross-prime descent.

## Keep character coefficients between contractions

Take a finite hypergraph of marked internal ports indexed by e, each in F_p, and one O-valued factor at every vertex v, where O is the integers of Q_p(zeta_p) with uniformizer pi=zeta_p−1. All marks on the same hyperedge use the same p-state variable; an inverted frame on one end simply negates that incidence's frequency. Freeze exterior variables at any named values. The reduced polynomial at v in the incident internal character variables has degree at most d_v, individual degrees below p, and its named table is given mod pi^E_v. For an averaged network,
```
Z = p^(-number of internal ports) * sum_all_internal_states product_v F_v.
```
The character formula is the finite integral sum of products of local coefficients over assignments satisfying sum of incident frequencies = 0 at *each internal port*, with the stated sign convention. It also works when a port meets more than two vertices. Indeed one orthogonality identity is applied per port; each factor's ordinary coefficients are integral before multiplication. External coefficients can also be retained if they were recovered to the stated precision, but no such claim is needed when external values are fixed.

Write L_v=max(E_v−d_v,0). The output is determined mod pi^min_v L_v, independently of network depth, total number of ports, or loops. Recover each coefficient array to L_v by its local Newton bank, then compute in coefficient space with integral operations. A telescoping product has one error in each term. Alternatively, contract any schedule in coefficient space: averaging a port becomes a zero-sum constraint, retaining some indices or multiplying in other indices uses convolution and hence does not divide. Re-emitting rounded evaluation tables and *then* inverting them at intermediate cuts can charge precision repeatedly; that is unnecessary.

The bound is sharp over the full indicated local degree classes on any such network, with the usual restriction d_v≤(p−1)r_v for r_v incident internal variables. At a worst vertex choose the product of Newton polynomials of weight d_v from the single-seam calculation, multiplied by pi^L_v. Every named evaluation of this perturbation vanishes mod pi^E_v. Set every other factor to 1. The output changes by the perturbation's constant ordinary coefficient, of valuation exactly L_v. No dependence on order can remove this example. This proves a worst-case bound, not that every input loses that many digits or that the computational cost is independent of treewidth.

## A smaller exact bound for registered subgroup support

If a factor's allowed character labels form a linear subspace H of F_p^r of rank k, choose a basis h_1,...,h_k. The map from named states i to (h_1 dot i,...,h_k dot i) is surjective. The factor is exactly a table on those k quotient variables. When all of H is allowed, it therefore costs exactly k(p−1) digits in the worst case, rather than applying the total-degree bound in the original coordinates. If the quotient polynomial is known to have reduced total degree d', the local loss is at most d', sharp in the full quotient degree class. The kernel example pulls back from the quotient and still changes the trivial character by a unit times the relevant power of pi, so the worst-case network bound with these improved local losses is sharp too. Named probes for the quotient Newton bank are implemented by choosing any preimage of each required state.

For example a binary cycle with factors F_v(x,y)=a_v+b_v xy has a one-dimensional local character support. It needs two named evaluations and loses *one* bit per local inversion, not two, notwithstanding the displayed degree two. Around a simple cycle the zero-sum rules force all frequency choices to agree, giving exactly
```
Z = product_v a_v + product_v b_v.
```
The whole cycle still loses only one bit when all tables have the same precision. At any chosen vertex the perturbation 2^(E−1)(1−xy) is invisible mod 2^E, and with all other factors 1 it changes Z by 2^(E−1). For comparison, if all four binary monomials at a vertex are permitted, (1−x)(1−y) supplies the genuine two-bit obstruction.

For edge-difference characters i_a−i_b on a selected graph of labels, the permitted support span has rank |V|−number of connected components (include isolated labels). A spanning forest gives a basis, because every other edge difference is a signed sum along its unique tree path. This applies in particular to ports selected from a marked tournament; reversing an arc negates the generator without changing the span. It is a useful explicit interface bound if the model really is difference-only. That support restriction is not automatic for a general tournament statistic or for an unmarked quotient. If the interface rank grows without bound, this argument does not produce uniform precision.

The graph-flow reading is exact at an edge with two incidents: duplicate frequency labels must match oppositely. The situation is analogous to the prime collar requiring a *named* certificate on each side, rather than a count of total hits, but the two combinatorial constraints are not identical.

## Ordinary tournament powers are a different measurement

The [exact degree calculation for powers of one tournament adjacency matrix](https://github.com/eliottcassidy2000/math/commit/4bfaa43c64c5ff72aa98d821446c98c2cf873721) counts the degree in the external edge bits of the expanded answer. Those bits are not averaged middle-port states. A contraction can have small local conversion loss and high external coefficient degree at once; pointwise evaluation at fixed exterior marks avoids needing to invert that last table. If the desired output is the full external polynomial reconstructed *from a rounded external table*, the degree obstruction reappears there. Ordinary summation over vertex indices introduces no averaging denominator, and encoding those indices in marked ports, if wanted, needs a separate degree check.
