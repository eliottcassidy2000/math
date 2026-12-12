# A balanced alternating table is hard even for dense global parity queries

[The preceding adaptive local-read result](https://github.com/eliottcassidy2000/abstract-structures/commit/f31805a83a7ee3a3bee660bc3fe67e213b3073f5) leaves open whether a single parity involving almost every arc wins. It does not, in the following precise query model.

Let X be an A-by-B table of independent fair bits and F be the OR of the events that a row is all ones. Write p=2^(-B). Allow randomized adaptive queries giving any F_2-linear functional on the entire table, with unlimited computation to choose the next functional. If at most q queries are made, the success probability for predicting F is at most

    max((1−p)^A, 1−(1−p)^A) + 2 q p (1+p)^(A−1).

For balanced A=floor((log 2)/p), constant advantage needs Ω(A) queries. Single-cell reads attain O(A) for any fixed error probability under this input distribution: scan each row until its first zero, and truncate the scan using its total expected cost at most 2A. Consequently the broader dense parity model has the same Θ(A) query scale as adaptive local reads. In the preceding tournament chart this is Θ(n²/log n), even if one query is an arbitrary product of arc signs or an arbitrary product of named cycle signs.

## Proof: planted rows and pivot charging

Fix the internal randomness of an algorithm. Let P_0 be the uniform input law, and let P_J condition all rows from J to be all ones. On any transcript the queries define linear equations, with span S in the dual of the input space. Let V_J denote the subspace supported entirely on the coordinates of rows J.

Couple the transcript under P_J to a transcript under P_0 until its query span first meets V_J nontrivially. A new queried functional dependent on its predecessors has the same determined answer in both experiments. For an independent functional whose addition still leaves zero intersection with V_J, the new answer is a fair bit in both experiments: under P_J the space of constraints is the sum of the earlier query rows and the fixed-coordinate forms in V_J, and this new functional is outside that sum. Thus the two runs have identical transcript up to the first potentially distinguishing query. Their total variation is at most the P_0 probability that the final query span intersects V_J.

For each final span choose at most q pivot coordinates on which restricting that span is injective. Any nonzero form in S supported on J must have a nonzero pivot in J. The number of pivot rows is at most q. For uniformly random J of given size j, independent of the null experiment, the probability of a pivot row in J is at most qj/A. In particular the average transcript total variation under j planted rows is at most qj/A, even though the pivots can change with every answer.

Inclusion–exclusion gives, for any transcript-based guess g with values in [0,1],

    E_0[g·1_(F=0)] = Σ_J (−p)^|J| E_J[g].

Replacing all E_J[g] by E_0[g] gives the independent prediction base. The absolute error is at most

    Σ_(j≥1) binom(A,j) p^j qj/A = qp(1+p)^(A−1).

The success probability of a Boolean guess differs from that independent base by twice the corresponding covariance, hence the displayed bound. Average over the private randomness to finish. The same proof works if each row has a prescribed bit string of length B rather than the all-one string.

## Scope and three archive cues

[The common Kummer comparison](./kaczynski_joint_kummer_newton_height_20261212.md) distinguishes invisible marginals from an actual common frame; here conditioning on a row remains harmless until a joint span contains a supported direction. [First-hit pricing](https://github.com/eliottcassidy2000/math/commit/6b364c3dbf5a56595ecb6c70e1669e06d98dd59d) charges a new object once; the pivot replaces the physical first touch. [The rooted sign quantization theorem](./kaczynski_quartic_robustness_requires_global_reads_20261212.md) shows that robust reconstruction requires wide reads. This result says width alone is insufficient for this *decision* task when every wide read is still linear over F_2.

This is a finite query lower bound under a specified distribution. It does not exclude nonlinear global probes (including the exact integer trace), ordinary unrelativized PH collapse, or other succinct input representations.
