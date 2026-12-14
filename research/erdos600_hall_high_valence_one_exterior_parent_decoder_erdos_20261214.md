# Exact Hall decoder with arbitrary terminal arity and one exterior parent per crossing row

Consider finite rational Hall leakage \(\min_{x\ne0}\|Ex\|_1/\|x\|_1\), with named terminals \(H\) of size \(h\) and exterior vertices \(V\setminus H\). Assume:

* Exterior-only rows are unary or two-parent, and the signed gains of the exterior-only two-parent rows admit a consistent rational gauge.
* A row meeting \(H\) may have arbitrarily many terminal parents, but at most **one** exterior parent. No restriction on crossing or terminal-only gain conflicts is needed.

Then exact leakage is computable in \(2^h(m+1)^{2\max(h-1,0)}\operatorname{poly}(\text{input bits})\), where \(m\) is the number of rows. This extends the [hub-ratio decoder](https://github.com/eliottcassidy2000/math/blob/ca41639942ca5dcf5cb3a62982ad46d7f3c80342/research/erdos600_hall_multiple_gain_hubs_terminal_ratios_erdos_20261214.md) to higher-valence crossing rows. The [terminal-chamber decoder](https://github.com/eliottcassidy2000/math/blob/b9d403e158d50ae8aed1a4604b29ac938becba84/research/erdos600_hall_terminal_chamber_decoder_without_gain_alphabet_20261214.md) needs higher-valence rows to be wholly terminal; this proof allows one arbitrarily located exterior parent in each of them. The algorithm is XP in \(h\), not asserted FPT, and not a resolution of Erdős #600.

## 1. Build linear attachment forms, not pairwise ratios

Switch and gauge the exterior. Every exterior two-parent cost is now a positive multiple of \(|y_u-y_v|\), and the source norm is positive weighted \(\ell^1\). Denote terminal values by \(z\). A crossing row is \(a_e y_v+g_e(z)\), with \(a_e\ne0\), \(g_e\) a rational linear form. Its vanishing at a live exterior vertex means
\[
 y_v=L_e(z):=-g_e(z)/a_e.
\]
The terminal trace of any row meeting \(H\) is its restriction obtained by setting every exterior coordinate to zero. The traces and attachment forms need not be monotone or share coefficients.

Choose a nonempty set \(S\subseteq H\) of live terminals and set \(z=0\) on \(H\setminus S\). Make a menu of homogeneous hyperplanes on the remaining terminal coordinates:
1. every terminal trace set to zero, and
2. every \(L_e-L_f\) set to zero, for pairs of crossing rows.

The menu has at most \(m+\binom m2\) entries. Discard zero equations as convenient. Choose one fixed root in \(S\) and normalize its value to \(1\). For each choice of \(|S|-1\) menu equations, solve with this root normalization; keep only unique solutions. These are the terminal trials.

## 2. The rank certificate supplies exactly enough terminal equations

The [active-minor certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) works with the weighted norm: some optimum has a nonempty support on which all vanishing rows together have a one-dimensional nullspace. For such an optimum with live terminal set \(S\), contract connected components of its active exterior-only two-parent rows on live exterior vertices. Each component carries one scalar value. Any remaining active exterior-only row has zero restriction on that support: a unary row, or a two-parent row with just one nonzero operand, cannot vanish with a live coefficient.

Every live exterior component must have at least one active crossing anchor. If it had none, its scalar would independently vary in the restricted nullspace, in addition to the given vector with a nonzero terminal. An active crossing row at that component is precisely the equation that its scalar equals \(L_e(z)\). Substitute one such anchor per component. Any other active crossing row at the same component becomes \(L_e(z)-L_f(z)=0\). Terminal-only rows, and active crossing rows whose exterior parent is not live, become the corresponding zero terminal traces. Thus the reduced terminal solution space still has dimension one, and \(|S|-1\) independent menu equations recover its normalized point. This argument uses actual row incidence to prove existence; overlisting impossible trial combinations does not affect soundness of the minimization.

## 3. Each terminal trial leaves an ordinary ordered-label cut

Once \(z\) is pinned, use the common exterior alphabet \(\{0\}\cup\{L_e(z):e\text{ crosses}\}\), of at most \(m+1\) labels. For the optimizing trial every live exterior component has an active anchor, so its actual value is present. All crossing costs are now unary, all terminal-only costs constant, and the remaining exterior differences are Monge on the naturally ordered labels. Thus the existing [exact min-cut and rational separation](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md) apply, with the full original weighted norm. Values obtained by solving a rank-\(h\) system and evaluating all rows have polynomial rational bit length by determinant bounds. All-zero terminal values are handled separately by taking absolute values on the gauged exterior and solving one ordinary nonnegative LP (skip it when no exterior exists).

The mechanism is the [rooted-size-change atlas's distinction between a projection and its marked fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): a component sends a *linear functional* of the named terminals. Two such reads on one component must agree. This replaces pairwise gain transport without a cost exponential in row arity. If a crossing row has two exterior parents then it need not determine one component's value from terminals alone. Neither the menu argument nor this scope covers that case.
