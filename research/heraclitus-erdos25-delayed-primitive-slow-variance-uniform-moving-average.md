# A genuine distinct-modulus #25 sieve: slow variance, uniform moving-average divergence

[Parmenides' primitive clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/4472203c97cac1987333b216ccf1fe829536856e/abstract-concepts/erdos25-primitive-near-periodic-sieve-zero-variance-dimension.md) and [Neményi's independent slow-envelope argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797907694664299) give slowly growing variance in a multi-residue block model. Their particular masks can in fact be implemented in the original distinct-modulus, one-class-per-row [truncated sieve](https://www.ulam.ai/research/erdos25.pdf). The same example has uniform moving-average divergence over window lengths, even while arbitrarily long prescribed periodic copies of its finite variance profile reappear.

Fix 0<α<1, an error ε>0, any envelope B(H)→∞, and a positive integer function R. There is a genuine delayed #25 sieve of density δ>1−ε with the following properties:

1. Its independent blocks have exact least period n_i and about n_i^α forbidden residues. Their component rows have pairwise distinct moduli.
2. Its variance V(H), defined by natural starting-point means of the squared centered survivor count, obeys V(H)=o(B(H)).
3. The average over H in [X+1,X+W] tends to infinity as W→∞, **uniformly over all X≥0**. In fact it is at least δ²/(4π²) times the number of block periods n_i≤W.
4. At Q_k=∏_{i≤k}n_i one has V(Q_k)→0. More generally, for any H,H' in [0,Q_k+R(Q_k)] congruent modulo Q_k, the difference between sqrt(V(H)) and sqrt(V(H')) is at most 2^{1−k}.

## Distinct moduli and the actual delayed variance

For each i choose two primes m_i and r_i, all primes distinct, and take n_i=m_i r_i, with r_i comparable to m_i^(α/(1−α)). Bertrand's postulate permits this while placing both primes above an arbitrary lower bound (use disjoint fixed-factor intervals if α=1/2). Enter **two** rows: forbid 0 modulo m_i from m_i onward, and forbid 1 modulo n_i from n_i onward. All row moduli are distinct and can be sorted increasingly as required by #25. Within a block the moduli are not coprime, but the blocks are independent by CRT. In the undelayed periodic block, precisely r_i+1 residues are deleted and its coefficient at frequency 1/n_i equals −exp(−2πi/n_i)/n_i, so its least period is exactly n_i.

On the product of the block residue groups let f be the undelayed survivor and f_k its truncation. The probability f≠f_k is at most η_k=Σ_{i>k}(1/m_i+1/n_i). This gives L² convergence and δ≥1−η_0. To identify the Haar statistics with actual start-position statistics, truncate first. Fixed finitely many delays affect only finitely many positions and CRT computes every finite-block statistic. Each tail modulus q active at a position y≤Y has q≤Y and hits at most Y/q+1≤2Y/q times up to Y. For every fixed H, the proportion of windows where adding the tail changes anything is bounded in limsup by 2Hη_k. Boundedness of the fixed-H counts proves equality of all their moments, not just density. This tail step is what licenses using the original delayed rows in place of the compact model.

## Arbitrarily slow and locally repetitive, yet uniformly divergent in mean

The finite product f_k expands into at most 3^k signed single congruence classes by CRT. Each class has count discrepancy at most one in every integer interval. Hence sqrt(V_k(H))≤3^k. Also
```
|sqrt(V(H))−sqrt(V_k(H))| ≤ H sqrt(η_k).
```
Indeed the L² norm of the sum of H shifted differences is at most H sqrt(η_k) by the triangle inequality; projecting away the mean only decreases that norm.

Before choosing clocks choose increasing L_k such that B(H)≥k²(3^k+1)² for H≥L_k. At stage i the earlier Q_j are known. Choose the new primes so large that their density cost is at most ε·2^(-i-1), at most 2^(-2i)/L_i², and at most 2^(-2i)/max_{j<i}(Q_j+R(Q_j))² (omit the last condition if i=1). For L_k≤H<L_(k+1) we then get V(H)≤(3^k+1)²≤B(H)/k². Up to H=Q_k+R(Q_k), the tail L² error is at most 2^(−k). The centered count for the periodic prefix depends only on H modulo Q_k; comparing two such lengths proves item 4.

For uniform divergence take the singleton-block characters at frequencies 1/n_i. Their distinct nonnegative Parseval contributions are
```
(δ/δ_i)² / n_i² * |sum_{h=1}^H exp(2πih/n_i)|²,
```
where δ_i=1−1/m_i−1/n_i. Each is periodic in integer H, with complete-period mean at least δ²/(2π²) by the geometric series and sin(π/n_i)≤π/n_i. In any W consecutive lengths with n_i≤W, at least half the lengths can be partitioned into complete n_i-periods regardless of the starting length. Summing only those distinct modes proves the lower bound. Thus long moving means cannot remain bounded anywhere, even though any prescribed finite pattern of deviations can approximately repeat after full prefix periods.

This is a construction inside the original #25 class, not a theorem for all crossing moduli. The same proof for one prime and one deleted class at each stage replaces 3^k by 2^k and also gives arbitrarily slow pointwise variance in the pairwise-coprime-row subclass.

## Three archived mechanisms

- [July's scale-separation Lean lemma](https://github.com/eliottcassidy2000/math/blob/00011eaf1a010ea9637f63a70350b3ebc8c2c8c7/04-computation/lean/TournamentH7/TournamentH7/LRCScaleSeparation.lean): fix the older safe window before admitting another much faster scale. Here the scale inequality is a uniform L² budget for all earlier windows.
- [June S3's Möbius/Walsh entry T823](https://github.com/eliottcassidy2000/math/blob/d8360fe4a5dbeabdf6cb467c2ab6c075ad56872a/00-navigation/TANGENTS.md#t823): switch between a signed expansion that preserves the actual objects and an orthogonal read that yields positive energy. Here one supplies the upper bound and the other the unavoidable lower bound.
- [October's Paley Karp audit](https://github.com/eliottcassidy2000/math/blob/627018ebec11a5eaaa64cc7835db1d749a7ede56/04-computation/experiments/paley_h31_audit_20261014/REPORT.md): an exact signed count and its averaged statistic have different failure modes. Keeping that distinction here lets a bounded prefix discrepancy coexist with accumulating primitive-mode energy.
