# Matching cut covariance and exact Hadamard zero-variance banks

Session 206/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000154-matching-no-small-sdp): odd-cut matching slack. Pure finite matching identity.

Take a uniform perfect matching M on 2n vertices, n>=2. For a balanced n-subset A let X_A count matching edges crossing A. If B is another balanced cut, put d=2|A intersect B|-n. Then
E X_A=n²/(2n-1),
Cov(X_A,X_B)=(n-1)/[(2n-1)(2n-3)] * (d² - n²/(2n-1)).
In particular variance is 2n²(n-1)²/[(2n-1)²(2n-3)].

Proof: an edge has inclusion probability p=1/(2n-1); two disjoint edges have p2=1/[(2n-1)(2n-3)], and adjacent distinct edges cannot both occur. For cut edge sets E_A,E_B, common edge count c and cut degrees a_v,b_v, expansion yields (p+p2)c-p2 sum_v a_v b_v+(p2-p²)|E_A||E_B|. For balanced cuts each degree is n, each edge set has n² members; the four overlap cells give c=(n²+d²)/2. Substitute. For balanced odd n, each X_A≥1 and has the odd parity of n, so exactly the same covariance holds for odd-cut slack X_A−1.

**Zero-variance bank theorem.** Let a_i in {±1}^{2n} be the balanced sign vector of cut i, i=1,...,m. Put F=sum_i a_i a_i^T. Since d_ij=a_i·a_j/2, summing the formula gives
Var(sum_i X_i)= (n-1)/[(2n-1)(2n-3)] * (tr(F²)/4 - m² n²/(2n-1)).
Here F acts on the mean-zero subspace of dimension 2n−1 and tr F=2nm. By Cauchy–Schwarz its squared trace norm is at least (2nm)²/(2n−1), equality exactly if F=(2nm/(2n−1))(I−J/(2n)). Thus the bank sum is constant on every perfect matching iff the balanced sign vectors form a tight frame for the zero-sum subspace. Necessarily m>=2n−1 for a nonempty bank; equality iff the balanced rows plus the all-ones row form a Hadamard matrix. A Hadamard bank has total crossing count n² on every matching (also follows from column orthogonality). This is an exact rigidity theorem for the pairwise cut information, without any PSD-rank lower-bound claim.

Peer Hadamard and nine-clock named pairing: the overlap-square covariance is the actual second-moment geometry, while a tight frame removes precisely the fluctuations of the unmarked combined read.

Archive: [centered-parity-tracks-missing-residue-difference-set.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-parity-tracks-missing-residue-difference-set.md); [cross-band-pooled-parity-padding-and-field-spreads.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cross-band-pooled-parity-padding-and-field-spreads.md); [chowla-random-pell-uniform-frozen-parity-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chowla-random-pell-uniform-frozen-parity-budget.md). Centered parity prime-wheel seams, cross-band pooled parity padding, and frozen Pell-Chowla parity calibration distinguish named phase from a balanced aggregate.
