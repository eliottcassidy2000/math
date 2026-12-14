# Forgetting the normal basis changes the prime-power carry budget from linear to exponential

Put D=p^a in characteristic p and exclude the rational points (including infinity). Keep Parmenides's definition of **basis-blind**: the *same coordinate acceptance rule* must give the same set of actual points for every normal basis. This is not a claim about rules using field multiplication or additional marked data. In this model the complete spectrum and the exact point-edit cost between consecutive feasible bank sizes are explicit.

The [gcd-class criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) identifies the basis-change orbits with gcd classes modulo z^D−1. Here z^D−1=(z−1)^D. The ideals of successive heights j=0,…,D have q^j elements, and the unit group acts transitively on each consecutive difference. Thus for j=2,…,D the nonrational layer has weight (q−1)q^(j−1); heights zero and one together form the rational field. Frobenius on height j has exact cycle length p^ceil(log_p j): the least positive power k acting trivially on that layer has (z−1)^j dividing z^k−1, and the multiplicity at 1 in z^k−1 is exactly p^v_p(k). Consequently the gcd layer usually packages many cycles whose shared Frobenius order alone does not name them.

The feasible sizes are exactly the base-q words whose units digit is zero and whose other D−1 digits are independently 0 or q−1. Each such size determines a **unique** basis-blind bank because the superincreasing weights give distinct base-q expansions. Sort those banks by size, indexing the choice of heights by a binary integer from 0 to 2^(D−1)−1 with the smallest weight as bit zero. At a step with t trailing ones in that binary index, the added layer has size (q−1)q^(t+1), and the removed layers have total size q^(t+1)−q. Therefore the size increment and actual edit cost are exactly

    size increment = (q−2)q^(t+1) + q,
    symmetric difference = q^(t+2) − q.

## The sharp binary penalty in the same size grid

When q=2 the permitted bank sizes are all even integers up to 2^D−2, so the comparison is on the identical progression as the [named-frame minimax walk](https://github.com/eliottcassidy2000/math/blob/04ee94c4c080e512f483082bc2b3c2c8181d2a9a/research/projective_frobenius_coherent_minimax_bank_walk_20261214.md). If T=2k>0 is the target, the worst change through T is

    blind: 2^(floor(log₂ k)+2)−2,
    named: 2L−2,

where L is the smallest Frobenius orbit length whose cumulative stock reaches T. For the first formula, the longest carry through index k flips the bit at floor(log₂ k) when it first turns on. For the second use the named walk theorem. At full stock the ratio is (2^D−2)/(2D−2), since L=D. Over F_(2^8), the blind walk has a forced 254-point replacement at 126→128; the named walk has worst step 14 across the whole run. Both statements preserve the same two-point increment. At 14→16 the blind edit is 30, versus the named walk's optimal prefix budget of 14.

The obstruction is therefore not lack of sizes in the binary tower. It is the size of the atomic unit enforced by forgetting the frame. With multiplication, selected field elements, or an explicitly named normal basis available, that equivalence requirement changes.

## Archive transfers

- [Necklace normal-basis addresses](https://github.com/eliottcassidy2000/math/blob/9a45eb6faf36a865b7e9443c70ec04706c58dbaa/research/projective_frobenius_compact_actual_bank_via_normal_basis_necklace_rank_20261214.md) permit individual cycles; here the unit action merges them into valuation layers.
- [Exact Beatty division](https://github.com/eliottcassidy2000/math/blob/a551081f3b038f2c87cb9398e1068cad5a338584/05-knowledge/results/session125_origin32_numeration_20261031/numeration/BEATTY_BRIDGE.md) distinguishes canonical digits from represented size. The binary index here increments uniformly while the base-q size need not.
- [Prime-power first split layers](https://github.com/eliottcassidy2000/abstract-structures/blob/8397597bd1f7f1fc268cd94549c72d57c09565d6/abstract-concepts/prime-power-frobenius-descent-first-split-layers.md) use valuation of period spaces to restrict a descent test; the valuation here is of the coordinate polynomial and imposes a different, exact carry cost.

## The average cost has a separation too

For q=2 and D=2^a, put M=2^(D−1)−1, the number of two-point increments. The unique blind walk has total edit cost
     
    (D−2)·2^D + 2,

since t trailing ones occur on exactly 2^(D−2−t) transitions and each costs 2^(t+2)−2. Its mean therefore grows as 2D.

The named walk's mean is at most 2a. To see this, let W=2^j be the one denomination added at a step of Hadamard's selector. Before that addition, the strictly smaller stock is full in the corresponding recursive frame. The old target is thus congruent mod W to S_<W=2^(W/2)−2 (including W=2). Since W divides 2^(W/2), the new target y is divisible by W. The edit therefore costs at most 2·min(D,2^v₂(y))−2. Summing this bound over y=2,4,…,2^D−2 gives a·2^D−2D+2, by the geometric frequencies of the two-adic valuation, which is at most 2aM. Thus losing the frame costs a factor at least on the order of D/log D even when amortizing over all possible sizes, not only at the single worst seam.
