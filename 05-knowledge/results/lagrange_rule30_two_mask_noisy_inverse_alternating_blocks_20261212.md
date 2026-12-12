# Noisy Rule 30 masks: sharp logarithmic amplification on a fair ring

**Proved.** For a fair independent width-w ring row x, let Φ(x) be the two consecutive change masks on the same characteristics. Define
$$
D_x(e)=\max\{d_H(x,z):d_H(\Phi(x),\Phi(z))\le e\}.
$$
With probability tending to one as w grows, simultaneously for every integer 8≤e≤2w,
$$
D_x(e)=\Theta\!\left(e\log(1+w/e)\right)
$$
with absolute constants. The upper bound holds also for 1≤e≤7. Thus the nearly injective [two-mask inverse](https://github.com/eliottcassidy2000/math/commit/d9f83452f474ed0551fe89b31f549f1bf4f9353e) does not have bounded inverse Lipschitz constant on typical long rings: even a constant budget can hide a logarithmic-size alternating block. This concerns adversarial ambiguity with at most e mask bit differences, not an iid error channel, later-time uniformity, or a fixed-seed claim.

## Deterministic interval certificate

Write M_i=x_i OR x_(i+1), y_i=x_i XOR M_(i+1), and N_i=y_i OR y_(i+1); Φ=(M,N). Suppose x,z have Hamming differences e_M and e_N in the two mask layers. Whenever position i agrees but i+1 differs in the input, [Hadamard’s propagation rule](https://github.com/eliottcassidy2000/math/commit/d9f83452f474ed0551fe89b31f549f1bf4f9353e) implies that one of M_i,M_(i+1),M_(i+2),N_i differs. Each differing M position can charge at most three such entrances, and each differing N position at most one. The input disagreements therefore form ≤3e_M+e_N circular runs, except that an all-different pair is one run. Within each such run, both bits are complemented on every internal edge; agreement of its OR output forces the original adjacent bits to be opposite. Cutting at internal edges where M differs gives a cover of the disagreement set by at most **4e_M+e_N+1 disjoint alternating intervals in x**.

Conversely, flip all the bits in any circular alternating interval of x. An M bit can differ only at one of its two boundaries, at most two differences. An N bit uses the four sites i through i+3. Entirely inside the alternating interval, y and its modified version are opposite alternating words, so their OR remains one. Entirely outside, nothing changes. At most six N windows cross a boundary. Thus one flip costs at most eight mask bits. The bound adds for disjoint alternating intervals by performing sequential flips, since an untouched interval is still alternating in the intermediate input. These deterministic statements include short intervals and wraparound.

## Typical upper bound

For fixed disjoint circular intervals, m in number with total length d, the probability all are alternating is 2^(m−d), by independence on their disjoint vertex sets. There are at most binom(w,m)binom(d−1,m−1) such choices: select their starting sites and assign the positive lengths in circular order, ignoring overlaps in the count. For each m the chance of any such cover with d≥8m log₂(ew/m), where e in this logarithm is Euler's number, is at most a constant times (ew/m)^(−5m) by summing the geometric tail in d and bounding both binomials by (ew/m)^m. Summing over m gives o(1) (split at √w). Thus every cover has total length O(m log(ew/m)). Apply the deterministic interval certificate with m≤5e, and use monotonicity of m log(ew/m) up to w and the trivial cap w. This proves the upper bound simultaneously in the error budget e.

## Typical lower bound and what it means for noisy recovery

For each m from 1 through ⌊w/4⌋, split into disjoint test blocks of length L=max(1,⌊(log₂(w/m))/2⌋), ignoring a final partial block. Each is alternating with independent probability 2^(1−L). For L=1 all blocks qualify. Otherwise the mean number is at least √(wm)/L≥2m, since √(w/m)≥2^L≥2L. It is also Ω(√w/log w). A binomial lower-tail bound and the union bound over m show that with probability 1−o(1) these blocks contain at least m alternatives for every m at once. Flip any m of them. That changes mL input bits at a cost of ≤8m mask bits, giving the lower bound with m=⌊e/8⌋.

If the actual received masks have up to e adversarial errors, candidates within that budget lie in pairwise mask distance at most 2e. Conversely any two mask strings at distance ≤2e have a shared radius-e transcript by splitting their differing coordinates. Thus the modulus above quantifies worst-case ambiguity up to universal constants when one candidate is the sampled fair row; it is not a claim of unique correction or an algorithmic running-time bound.

## Exact replay

For widths 2,…,9 checked all 349,520 pairs of bit rows. Every 0→1 entrance in their disagreement indicator had a differing bit in the four-mask-position window, and each internal agreeing-OR edge was alternating in the original row. Also checked all 16,296 flips of a single alternating interval over these same rings, with at most eight changed mask bits in every case.
