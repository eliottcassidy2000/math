# Sparse flip repairs handle any fixed global pin fraction at power-close wall clocks

The [earlier short-repair packing](https://github.com/eliottcassidy2000/abstract-structures/blob/92c24d367c2ed221eee0b311a2334b7339567d5c/cards/marked-ray-escape/gilbreath-scalar-clock-local-repair-with-global-pins.md) takes full subset sums inside chosen templates. Instead, sample **only sparse flips** per superblock. This cheapens both conditioning on pins and the ambiguity of the starting sign board. One can mark a much smaller repair while tolerating any fixed fraction of adversarial pins, without imposing a distribution on the actual prime inequalities.

Let H=N^α, 17/30<α<1, and take clock primes p∈[N−2H,N−H] in the actual-prime source, single freely signed layer model. For every fixed η<1 and almost every such clock, after pinning an arbitrary η fraction of the first floor(H/2) sites, **from any starting sign board, every target residue has a repair with**
```
N^(1−α) exp(O_η(sqrt(log N)))
```
**unpinned flips**. There are in fact at least N^(2α−1) exp(−O_η(sqrt(log N))) disjoint groups, each furnishing such repairs on its own. The exceptional set is chosen before the pins and starting assignment. At α=3/4 the exponent for repair size is 1/4+o(1) rather than the earlier 11/20 example, even after any fixed fraction short of all sites is pinned.

## Sparse collision count independent of the board

Set L=log N, take superblocks of S=ceil(exp(sqrt L)) source sites and draw uniformly from the t-element subsets of each block's deterministically unerased gates, where t=ceil(8 sqrt L). The deterministic erasures are zero or over-cap actual differences, o(H) sites as in the [power-close collision proof](https://github.com/eliottcassidy2000/math/blob/70dc34671c0626d3412ce744fafa0d47190ae0ce/research/gilbreath_almost_all_power_close_wall_clocks_collision_energy_20261214.md). Discard empty candidate families. For each remaining block and prime p, let F_b(p) be the probability that two distinct sampled flip sets **could** collide for at least one starting sign assignment.

Fix the two subsets. Their symmetric difference has at most 2t sites, so at most 2^(2t) starting-sign patterns affect this comparison. For each such pattern the integer subset-sum difference is nonzero by superincreasing binomial magnitudes on the first Lucas block. Divide by the starting binomial and clear the common denominators at cost O(S log N) in log magnitude; both the divided factor and denominators are units at every clock prime in the window. Hence at most O(S) of those primes can divide the resulting nonzero numerator. Summing first over clock primes and then over pairs gives
```
Σ_p F_b(p) ≪ S·2^(2t).
```
Do this before selecting a starting assignment or pins. There are J≍H/S blocks. By [Guth–Maynard's short interval prime count](https://arxiv.org/abs/2405.20552) and Markov, outside o(H/log N) clock primes,
```
Σ_b F_b(p) ≤ J N^(−α) exp(C sqrt(log N))
```
with a sufficiently large absolute C.

## Pin conditioning costs only the size of a sparse sample

Choose any fixed η' strictly between η and 1. In at least c_η J superblocks the total unavailable fraction (prescribed pins plus deterministic erasures) is at most η', whatever the positions of the pins. In each such block, require both sparse flip sets to avoid the unavailable sites. Each avoidance probability is at least ((1−η')/2)^t for large N, because t≪S and the unpinned retained population is at least (1−η')S; the original sampling population is no larger than S. Conditioning thus multiplies the worst-case off-diagonal energy by only exp(O_η(t)), not by an exponential in the number of pinned sites. The diagonal energy is at most 1/binom(floor((1−η')S),t)≤N^(−6) for large N. All bounds hold uniformly for every starting board. Prescribed signs at pinned sites are just fixed parts of that starting board.

Increase the fixed coefficient in the exponential threshold. Among the good superblocks, all but o(J) have collision energy at most N^(−α) exp(C_η sqrt(log N)) for every starting board with the given pins. Indeed the sum of the per-block upper bounds is at most J N^(−α) exp(C'_η sqrt(log N)); choose C_η>C'_η. Each of these blocks therefore has at least N^α exp(−C_η sqrt(log N)) distinct sparse repair residues by Cauchy–Schwarz. The usable block selection may depend on the pins and p, but not on the starting signs or the requested target.

Take groups of at most N^(1−α) exp(O_η(sqrt(log N))) such disjoint blocks, enough that their attainable set sizes sum to at least 2N. The prime-field sumset inequality fills the clock in each group. A choice from each block flips exactly t sites there, so the group repair changes at most t times the group size, with t absorbed in the same exponential bound. Packing groups among the ≫_η J available blocks gives the stated disjoint group count. Every repair is relative to one named starting board, not an integer combination of multiple independently realized boards.

Three earlier routes: [disk/annulus factorization](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/hderiv-disk-annulus-split-hside-and-transpose-kps-S128c153.md) for evaluating the correct local source model before a global transport; [the bounded lone-runner proof pipeline](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-efficient-proof-pipeline-up-to-14-and-formalization-s599.md) for building sufficient small local witnesses rather than searching the whole state space; and [Brouwer sign versus magnitude](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/brouwer-is-the-sign-the-cubic-obstruction-factors-into-degree-times-SOS-kps.md) for separating the actual orientation of an increment from its size. This theorem controls frozen signs with actual prime inputs and arbitrary prescribed starting signs. It does not construct alternative actual prime triangles or constrain the true wall remainder.
