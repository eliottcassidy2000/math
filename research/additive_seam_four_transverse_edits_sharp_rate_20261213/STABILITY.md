# Stability at the sharp probe density

The [binary all-budget proof](ALL_FIXED_BUDGETS.md) gives a quantitative form of the tree-shell conclusion for k≥5, regardless of how large the maximum degree might be. Put V=S_j for k=2j+1 and V=S_(j−1)+3^j/4 for k=2j. Let Δ=E−(2−1/(2V))q be the surplus above the limiting linear bound. Keep T as the sum of degree minus four on all higher-degree stars, and let g count the ordinary (degree three or four) vertices outside the counted low-root shells. In the even case put σ=L_j−(3L_(j−1)−e_(j−1))/4, the nonnegative slack in charging the final layer; take σ=0 in the odd case.

The previous shell accounting is unchanged if these vertices and slack are kept instead of dropped. It reads
$$
  q\ge V l-(V-3)T+g+\sigma .
$$
Using E=(4q−l+T)/2 yields the sharp-form penalty
$$
  3T+g+\sigma \ \le\ 2V\Delta .
$$
Thus an O(1) excess for a fixed edit budget allows only O_k(1) total degree excess and only O_k(1) ordinary rows outside those shells. In the even case, 4σ counts boundary-layer incidences not used by the parent layer (with an unconnected boundary vertex counted as slack), so only O_k(1) such incidences can be wasted. This is a counting stability statement, not an isomorphism classification of all bounded-surplus boards.

There are exact small cyclic packets in the concrete replay: six edits at 3,792 rows with six cyclic sheets and seven edits at 2,880 rows with nine cyclic sheets. Their voltages are small integers; the same assignments work in every cyclic modulus at least six or nine, respectively, because every potential short color-closed cycle has a nonzero integer voltage of smaller magnitude. The general finite-group lift of the proof is needed only for arbitrary larger fixed edit budgets.
