# Short Collatz joins cannot also land far below their starting scale

The [two-arm chord sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/214bf86bd71befb1416fa4d4821cd38d39a8a4e7/abstract-concepts/chorded-collatz-two-arm-square-root-sieve-logarithmic-barrier.md) gives a logarithmic time barrier without restricting meeting height. [Shannon's finite exact join census](./chord-cap-collatz-joins-logarithmic-shortcut-threshold.md) also allows high meetings. If the join is meant to certify descent, the height is often part of the certificate. Here an unconditional time bound becomes stronger as the requested common height decreases. It holds for both signs of the shortcut map, allowing each arm to choose its sign independently.

Use shortcut T_s(n)=n/2 for even n and (3n+s)/2 for odd n, s=±1. Put λ=1−(log₂3)/2. For 0≤β<1 write δ=1−β and

    L(β)=δ/λ                when δ≤λ,
         1+δ−λ              when δ≥λ.

For every fixed ε>0, all but o(N) starts in [1,N] need more than (L(β)−ε)log₂N steps to reach N^β or lower on either rail. Therefore in any square-sum Hamiltonian path on [1,N], all but o(N) edges **either** have no signed two-arm meeting at height at most N^β **or** require combined shortcut length more than (2L(β)−ε)log₂N to make such a meeting. The same exclusion holds for all but o(N^1.5) of the edges of either circular cap. One may take the maximum with the no-height-restriction thresholds in the cited two-arm chord sieve.

For β=0.85, for instance, the lower limit of the combined time coefficient is about 1.445>4/3. For β=0 the lower limit is about 3.585 times log₂N. This is a lower bound on the cost of an early low certificate, not an upper bound on stopping time, and does not say that any meeting exists.

## Count the words only until their residue period fits

Fix a small parameter η>0 and Q=floor((1−η)log₂N). For either sign, every length-Q parity word occurs in exactly one class modulo 2^Q, by the odd multiplier induction. In a uniform random length-Q word, the number O_j of odd symbols in each prefix j≤Q satisfies simultaneously

    |O_j−j/2| ≤ η log₂N

except in a proportion o(1) of words, by the binomial tail bound and a union bound over j. Each residue class accounts for at most ceil(N/2^Q) starts, so these bad words cover only o(N) starts. Exclude them for both signs, and also the o(N) starts below N^(1−η). No statistical model of later parity is used.

To justify that the +1/−1 terms do not spoil the height estimate, take for instance the auxiliary floor N^(1/3) during this first segment. While the path is above it, each odd step has multiplier at least (3−N^(−1/3))/2, and each even step has multiplier 1/2. The prefix lower bound is

    log₂ T_s^j(n) ≥ (1−η)log₂N − λ j − η(log₂3)log₂N − o(1).

If the path first went below the auxiliary floor during j≤Q, this same estimate would hold at that first step and exceed (1/3)log₂N for small η, a contradiction. Thus it holds for all j≤Q. In particular the first Q steps cannot beat the typical λ rate by a fixed amount. If δ≤λ this already proves the desired time lower limit by taking η sufficiently small. If δ>λ, the height after Q remains at least N^(1−λ−O(η)). Every later positive shortcut decreases by at most a factor of two, even on the minus rail, so at least (δ−λ−O(η))log₂N more steps are needed. Taking η small gives the second branch.

## Carry the same meeting height across both arms

Any path edge with two nonexceptional starts and a shared landing ≤N^β must pay this time on each arm, regardless of synchronized or unequal arrival times. Along a Hamiltonian path at most two incident path edges are lost per exceptional vertex. In a circle cap the full square-sum graph has degree O(√N) at every endpoint (each possible square sum names at most one other endpoint), so o(N) exceptional endpoints lose o(N^1.5) edges. The [cap-law count](./first-25-chord-cap-square-sum-signed-collatz-density.md) makes that a zero fraction. This is why it is important to apply the endpoint lower bound to the same low landing, not just to two formal congruence words.

Archive parallels: the [144/1440 joint dyadic–ternary density test](./collatz-0110-joint-dyadic-ternary-1440-density-fence.md) keeps a single seed across two local reads; the [square-sum chord's exact named-port cost](./literal-radius-chord-two-slice-square-sum-stitch-floor.md) keeps the endpoints across long alternating paths; the [same-parity integer suffix comparison](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md) is a distinct warning against using a short residue certificate for an unpriced physical height requirement.
