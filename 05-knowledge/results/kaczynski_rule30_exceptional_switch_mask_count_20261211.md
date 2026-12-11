# Exact census of the odd third-level parity-switch exceptions

2026-12-11. In [Shannon's third-level classification](shannon_rule30_parity_switch_third_level_20261211.md), the exceptional masks for (q,r)=(5,1),(7,3) admit a short exact census, including the transpose overlap.

For any odd q>=3, let a row-type mask have one empty row, all other rows of degree q-1, and each missing-column label used an even number of times across those q-1 rows. Let A_q be the number of assignments of the q-1 distinct nonempty rows to column labels with all occupancies even. Then

    A_q = (q-1)! [z^(q-1)] cosh(z)^q
        = 2^(-q) sum_(j=0)^q C(q,j) (q-2j)^(q-1).

The second expression is the even-parity projection on the group of column signs. The number of row-type masks is q A_q. A mask is both row-type and column-type exactly when all missing labels point to the same column: having an empty column requires that column to be missing in every nonempty row. The intersection is therefore the q² full (q-1) by (q-1) blocks. Thus the exact union count, with no double counting under transpose, is 2q A_q - q².

* q=5: A_5=5+6 C(5,2)=65. The union has **625** masks, 25 of which are their own orientation type in this count (i.e., belong to both families).
* q=7: A_7=7+15·7·6+90 C(7,3)=3787. The union has **52,969** masks, 49 of which belong to both families.

The respective occupancy partitions are 4 or 2+2, and 6, 4+2 or 2+2+2. Replayed all 625 and 117,649 ordered assignments for q=5 and 7. Under the uniform law on the parity cube the exact probabilities of the exceptional patterns are 625/2^16 and 52969/2^36, since the upper-left (q-1) by (q-1) block freely determines an even-row/even-column mask. These are probabilities for the uniform parity-cube model only, not for actual Rule 30 trajectories.
