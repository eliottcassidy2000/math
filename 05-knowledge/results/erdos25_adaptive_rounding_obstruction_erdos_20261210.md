# Erdős #25: one large-prime rule can defeat every small rounded chart

2026-12-10. **Status: proved** obstruction to the [adaptive affine rounding criterion](erdos25_adaptive_affine_chart_cover_erdos_20261210.md), plus a legal pruning condition. This is not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. A single rule forces a full upper envelope

Let p be prime and take a height limit H≥0 and an integer budget limit 1≤B<p. If

    H B(B+1)+B < p,

there is a residue a mod p such that the single rule a mod p forces the union of rounded envelopes to be **all** of the profinite integers. This holds for every finite adaptive congruence cover with budgets E_j≤B, centers c_j/E_j of absolute value at most H, and chart moduli P_j dividing E_j (in particular it covers the stronger divisibility hypothesis b_j P_j|E_j of the analytic theorem). The number of charts is arbitrary.

Indeed, for each 1≤E≤B the possible numerators c have |c|≤H E, so at most 2HE+1 residues a solve E a≡c mod p, since E is invertible modulo p. The displayed bound leaves a residue avoiding all choices. This is constructive: take the first residue missing from that finite list.

Each chart r mod P, P≤B, meets a mod p by CRT. Their intersection is one class of modulus pP. In a chart of budget E and center c/E, its least rounded modulus is gcd(pP,E a'−c), where a' is a representative of the intersection class. The factor p is absent because a'≡a mod p and a was chosen to defeat E,c. The rounded class therefore contains the entire chart. With bP|E in lowest terms, the factor P does divide E a'−c, so the rounded modulus is exactly P. The weaker P|E version only needs containment, not equality.

Finally, any finite family of such charts that covers a mod p must cover **all integers**: its union is periodic modulo the lcm of its chart moduli, a number coprime to p, and a mod p visits every residue modulo that period. Thus all charts together round to the full space even when the measured union was tiny. Disjointness is not needed for this obstruction.

## 2. A permanent obstruction on every candidate log-dense sequence

Take rapidly increasing odd primes p_j with Σ_j 1/p_j<1/8, choosing each large enough for the preceding bound at H_j=p_j^(1/2), B_j=floor(p_j^(1/8)). Add one hostile residue rule at each p_j. Also include the rules 0 modulo every even modulus, so the full reciprocal sum of the moduli diverges but the even rules are fully covered by 0 mod 2. The Haar mass of the full union is at most 5/8.

Any log-dense sequence has cutoffs X≥p_j with log X/log p_j→1, by taking the first cutoff at least p_j. Eventually along these cutoffs every chart budget satisfying E≤(log X)^δ, or log E=o(sqrt(log log X)), is at most B_j, and every uniformly subpower center height is at most H_j. The active prefix includes the hostile p_j rule, so the rounded envelope is full there. Its excess is at least 3/8 infinitely often. Hence neither a single center nor even arbitrarily many arithmetic charts with these uniform bounds can yield vanishing upper excess on every rule family.

## 3. Prune by harmonic charge, not by rounding cost

The example is **not** an obstruction to the conjecture: its prime-rule tail is harmless by reciprocal summability. More generally, at each cutoff one may remove active rules I_X before running the adaptive envelope bound if

    Σ_{i∈I_X} (1+log(X/m_i))/(m_i log X) = o(1).

To see this, choose 0≤a_i<m_i. On n≥m_i a hit has n=a_i+k m_i with k≥1 and k≤X/m_i, so its total harmonic mass is at most (1+log(X/m_i))/m_i. Sum over removed rules, using their original activations. The remaining envelope only needs an upper bound by ν(A_X)+o(1); its excess relative to the remaining Haar union may be used as a sufficient condition. Fixed finite original subsystems still give the lower bound, since the pruning was only an upper-estimate device.

On the example, retain all even rules and only a slowly growing initial segment of the hostile primes, choosing it so the product of the retained primes has logarithm o(sqrt(log log X)). With center zero and that product as E, retained labels fit exactly; the discarded reciprocal tail tends to zero. So the combined method succeeds where adaptive unrestricted rounding fails.

The obstruction isolates a previously invisible direction: a prime outside *every* low chart modulus can be locally present in every chart while every local read loses it. This is analogous to the difference between shortest-vector sectors and complete integral generation on the [105-clock signed incidence lattice](https://github.com/eliottcassidy2000/math/commit/dc5115c0192b96154d0b9e2b798a7a7cddbc895d). The mathematical proof here is elementary CRT plus the earlier minimal envelope theorem.

## Addendum: exact terminal-window pruning, and why it cannot fix the obstruction

No multiplicity bound is needed to delete **all** rules with M<m_i≤X. Their delayed hits necessarily lie in (M,X], so their normalized harmonic charge is at most

    (1/log X) Σ_{M<n≤X} 1/n = (log(X/M)+O(1/M))/log X.

This bound is sharp even with one rule per modulus: use the zero class for every integer modulus in (M,X]; each n in the window is hit by its own modulus n. This bypasses the reciprocal-union charge for a whole terminal band and gives o(1) whenever log M/log X→1, including widths far beyond sqrt(log X). Thus all preceding cutoff criteria may be tested on any prefix m_i≤M(X) with log M(X)∼log X, while the harmonic comparison is still performed up to X. The Haar upper bound only decreases when this terminal suffix is removed.

By contrast the hostile residue obstruction remains after this deletion. Use cutoffs with log X/log p_j→2, obtained by taking the first log-dense cutoff at least p_j². Then p_j<M(X) for large j, while the same subpower height and reduced-modulus conditions imply H≤p_j^(1/2), B≤p_j^(1/8). The older active hostile rule still forces the full rounded envelope. The distinction is between an entire late activation window, which can be deleted by its elapsed harmonic clock, and an older sparse tail, which needs its own charge.
