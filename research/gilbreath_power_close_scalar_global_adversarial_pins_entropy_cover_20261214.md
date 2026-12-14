# Power-close wall clocks withstand a global adversarial pin fraction

The [per-block pin theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c1437f9fa4691f8e347a275cb624c906f7bb32d3/cards/marked-ray-escape/gilbreath-power-close-scalar-erasure-resilience.md) charges each pinned site by a factor 2 in collision energy. A small fixed family of overlapping templates improves this charge and allows the adversary to distribute its budget arbitrarily over the usable source prefix, after learning the clock. The source is still the **actual prime-gap tape**, and only one frozen comparison layer is free.

Let H=N^α with 17/30<α<1 and consider prime clocks p in [N−2H,N−H], all as in the [power-close collision theorem](https://github.com/eliottcassidy2000/math/blob/70dc34671c0626d3412ce744fafa0d47190ae0ce/research/gilbreath_almost_all_power_close_wall_clocks_collision_energy_20261214.md). Put L=floor(H/2). Allow any set of at most ηL pins within the first L source comparison sites, with any assigned signs. Sites outside this prefix may all remain fixed. For almost every prime clock the scalar coverage remains full for **every** such pin choice, provided
```
(1−α) log₂((1−η/2)/(1−η)) < 2α−1.
```
Equivalently η<(T−1)/(T−1/2), with T=2^((2α−1)/(1−α)). For α=3/4 this allows every fixed η<6/7, even when all pins are chosen after p and concentrated in part of the prefix. This is a robust support theorem; no claim is made about the actual signs chosen by the prime triangle.

## Stage 1: a fixed covering family for each superblock

Break the prefix into disjoint superblocks of S=ceil((log N)^3) sites; write J for their count, so J≍H/S. The deterministic zero and over-cap erasures from the earlier theorem occupy o(H) sites here. Add them to the adversarial pins and call all such sites unavailable. For any η'∈(η,1), a positive fraction of the superblocks have at most η'S unavailable sites, by total counting. The fraction is uniform in the pin pattern.

Choose 0<λ<η', and a template size t=ceil((1−α+ζ) log₂ N/(1−λ)) with a fixed small ζ>0. Put r=floor(λt). There is a family of
```
M = 2^(t D₂(λ||η') + o(log N))
```
templates, each an actual t-subset of the S positions, such that **every** unavailable set of at most η'S sites meets at least one template in at most r sites. Here D₂ is binary relative entropy. Proof: draw a uniform t-subset without replacement. For the worst unavailable-set size floor(η'S), the probability of exactly r hits is 2^(−t D₂(λ||η')−O(log t)−O(t²/S)) by the binomial-coefficient formula and Stirling, and having at most r hits is at least this probable. For smaller unavailable sets the favorable event is monotone. Draw M independently, with an additional polynomial-in-S factor after taking the reciprocal probability, and union-bound over at most 2^S possible unavailable sets. The same fixed family works in every superblock. This construction does not use p or the eventual pin choices.

## Stage 2: average all templates before the pins

For each template in each superblock, first delete only the deterministic erasures. Its signed subset sums over the integers are distinct, by the same superincreasing binomial ratios and bounded nonzero prime differences as in the power-close collision theorem. Two different subsets can collide mod p only if p divides the nonzero numerator produced by dividing by the shared starting binomial and clearing the next S denominators; its logarithm is O(S log N). Those denominators are p-units and the starting binomial is a Lucas unit. Hence the normalized off-diagonal energy summed over all the clock primes is O(S) per template, *even if few gates of some template survived the deterministic erasures*. Sum first over all J M template instances; the resulting total is O(SJM).

On a good superblock choose a template meeting at most r unavailable sites. After its adversarial pins, the off-diagonal energy grows by at most 2^r: condition two subset choices to agree on the pinned coordinates. The off-diagonal restriction is preserved on this event, so **no diagonal term needs to be magnified**. The chosen template has at least t−r unpinned gates and diagonal energy at most 2^(−(t−r)). For any pin pattern, the sum of the off-diagonal energies of all its chosen templates is at most 2^r times the sum of *all* the unpinned-template energies at that clock. Apply Markov before the pin pattern is selected; the exceptional count is
```
O(N S M 2^r / J).
```
For the other primes, choose the threshold with a fixed small constant depending on the guaranteed good-block fraction. Then the summed off-diagonal energy of the chosen templates is sufficiently below J²/N. Their diagonal term is at most J·N^(−(1−α+ζ)), which is o(J²/N). The Cauchy collision bound and Cauchy–Davenport across the disjoint superblocks now give full coverage. All unchosen sites and all prescribed signs only translate this attainable set, so each residue still uses one frozen board.

## Optimize the leakage allowed in a template

The exponent spent by M2^r is, up to an arbitrarily small margin from ζ and rounding,
```
(1−α) [D₂(λ||η')+λ]/(1−λ).
```
At λ=η'/2 it equals (1−α) log₂((1−η'/2)/(1−η')). Indeed differentiating the bracket ratio gives derivative of the sign of log(2λ/η'), hence this is its optimum. Choosing η' down toward η and then ζ small gives an exceptional count o(H/log N) under the strict inequality in the theorem. The count of clock primes is ∼H/log N by [Guth–Maynard's short-interval prime number theorem](https://arxiv.org/abs/2405.20552). This calculation shows why keeping only templates with zero pins is not optimal: paying for a controlled number of hits saves more in template entropy than it costs in collision energy.

Three independent archive routes: [fugacity interpolation](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fugacity-axis-and-vanishing-theorem.md) for tuning a fugacity (here the allowed number of encounters) instead of optimizing only the hard endpoints; [QR-shell decorrelation](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-2q-the-qr-minus-one-gate-on-the-correlation-constant-kps-s34.md) for doing the correlation sum on the relevant marked shell; and [wordwise Berggren calibration](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/berggren-transplantable-word-language-density-and-harmonic-subseries-codex-20260816.md) for separating an adaptive choice of a valid template from an equivariant global selector. Here the template bank is common, but the used template can depend on the pins; each resulting residue uses a single sign board, and the actual prime comparison law is still unproved.
