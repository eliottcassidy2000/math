# A sharp terminal-pressure threshold for supercritical CRT trees

Part of the tree model for Erdős #25, not a solution of the unrestricted problem. Use a locally finite forest with finitely many roots; assign globally pairwise coprime factors to the nodes and residues inherited along each path. Terminal children are leaves. At a live continuation prefix v at depth d the continuation events are independent Bernoulli variables with probabilities the reciprocals of the corresponding factors. Terminal children use a separate bank; t_v is the conditional probability of hitting at least one of them. A terminal congruence class starts contributing only at its full modulus.

**Theorem.** Suppose the mean m_v of the number of continuation children hit at v obeys

    μ_d e^(−ε_d) ≤ m_v ≤ μ_d e^ε_d,
    1<μ_-≤μ_d≤μ_+<∞,     ∑ ε_d<∞,

and put M_0=1, M_d=∏_(j<d) μ_j. Suppose also cτ_d≤t_v≤Cτ_d at each depth with c,C positive fixed constants, and t_v≤t_*<1. Then:

1. The live population on survival is comparable to a positive random multiple of M_d, with relative factors bounded uniformly in d. Survival has positive Haar probability when starting from a live root.
2. The infinitely live boundary not hitting any terminal has Haar measure zero **iff** ∑ M_d τ_d diverges (assuming a nonempty forest).
3. The activated union nevertheless has natural density on **both** sides: in the divergent regime use the periodic upper/lower boundary squeeze; in the convergent regime the sum of reciprocal terminal moduli is finite and gives a uniform direct tail bound. The density is the Haar terminal-union measure.

In particular, with means near a fixed μ>1, terminal chances τ_d proportional to μ^(−d)/(d+1) are summable on every ray but make the whole surviving population hit a terminal. Replacing d+1 by (d+1)² leaves genuinely positive uncovered Haar boundary, yet natural density still exists. These rates can be realized with finite fresh prime banks: use the divergence of reciprocal primes and pick primes small in reciprocal weight to hit each target mean within the specified tolerance; for terminal banks use 1−∏(1−1/p), which is comparable to the reciprocal sum at uniformly bounded chances. Enumerate nodes by level, so only finitely many primes have been used at each finite design stage.

## Weighted live-population proof in the actual nonstationary tree

Condition on a live root. For a continuation vertex v define w_v=1/∏m_u over its strict ancestors (w_root=1). Let W_d sum w_v over live vertices at depth d, exposing only continuation banks. This is a mean-one nonnegative martingale because each live v contributes expected next weight w_v. With E the total distortion ∑ ε_j, every w_v at depth d is between e^(−E)/M_d and e^E/M_d; thus E[Z_d] is comparable to M_d even with unequal node means. The conditional variance contributed by v is ≤w_v²/m_v, since a Bernoulli bank has variance at most its mean. Therefore the sum of expected squared martingale increments is O(∑ M_d^(−1))<∞. This is uniform for each subtree after rescaling its root weight to one. The martingale has an L² limit W and EVERY live subtree has probability at least κ>0 of a strictly positive limit, by Cauchy–Schwarz and the uniform second-moment bound.

On survival Z_d→∞: each Bernoulli continuation chance is ≤1/2, and each node has probability of hitting no child at least exp(−2 sup m_v)>0. Each return to 1≤Z_d≤B therefore offers a fixed positive chance of immediate extinction, so almost surely there are finitely many such returns on survival. Given the live states at depth d, their descendant martingale limits are independent, and W is the sum of their limits weighted by w_v. Hence P(W=0 | continuation through depth d)≤(1−κ)^Z_d. Conditional probabilities converge to the event indicator, proving W>0 on survival and the stated growth comparison.

## The two mechanisms for natural density

Conditioning on all continuation banks, terminal tests at live vertices are independent. The probability of no terminal on an infinite live cluster is the product of (1−t_v) over that cluster. Since t_v≤t_*<1, it is zero exactly when the total terminal pressure ∑_d∑_(v live at d)t_v diverges. On survival the growth comparison makes this equivalent to ∑ M_d τ_d.

If it diverges, the union of terminal cylinders through depth h and that same union plus the depth-h continuation cylinders squeeze the activated arithmetic set up to finitely many early activations for the lower set. They are finite periodic sets. The Haar difference decreases to the infinitely live, no-terminal boundary, hence tends to zero. This proves natural density by the squeeze.

If the series converges, the sum of actual reciprocal terminal moduli at depth d is the Haar expected sum of the terminal child reciprocals over all live parents there (multiply each conditional weight by its prefix weight). For a terminal bank its reciprocal sum is at most −log(1−t_v)≤t_v/(1−t_*). Thus the full reciprocal sum is O(∑ M_d τ_d)<∞. An activated residue class of modulus q contributes at most X/q hits up to X, so deleting the tail is uniformly negligible. Finite initial unions have ordinary densities equal to their Haar measures. The positive uncovered boundary on this side therefore does not cause an arithmetic defect; it only prevents the periodic upper bound obtained by adding every continuation cylinder from being sharp.

[Finite branching proxy replay](https://github.com/eliottcassidy2000/math/blob/d8f4a40aef1fe10465a56fd3e5ec5f439270a315/03-artifacts/scripts/hadamard_erdos25_supercritical_terminal_pressure_replay_20261211.cjs): forward offspring-count computation agrees with the backward terminal-pressure recursion in 21 configurations. This is a check of the mechanism, not a simulation of independent raw integer residues nor an assumption in the all-depth proof.
