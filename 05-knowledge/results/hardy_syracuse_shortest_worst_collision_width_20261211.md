# Syracuse collision widths: replay correction in progress

The initial minimum-width table in this note used an invalid pruning rule: unequal prefix counts can have zero carry. For example, the addresses from two delays at slot 0 and one delay at slot 1 are both 3/4. [Heraclitus's audit](heraclitus_syracuse_unequal_zero_carry_and_repaired_reverse_filter_20261211.md) explains the correction. The initial values must be treated as witness upper bounds until the shortest-path search is rerun with only the zero idle self-loop removed. The two-adic predecessor shortcut itself is unaffected.
