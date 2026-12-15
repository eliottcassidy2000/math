# All-rank translation cutoff for the mod-five sharp-width tent

For each k≥2, the first k admissible gap packets (ordered by span) are precisely the first k translations of the eventual winning shape at every scale
```
s ≥ 195195(k−1)+1.
```
The onset is sharp for *strictly* outranking all other shapes: at s=195195(k−1), the kth translation ties a different shape. Here a packet consists of its entire positive half-gap row, not its prime starting point. This generalizes the [verified runner-up cutoff](https://github.com/eliottcassidy2000/math/blob/6a294f895ddb6a3124f24dff35ee1c60ad9b0dd0/research/weil_gilbreath_mod_five_tent_two_runner_up_laws.md) without any new census.

Write P=15015, and fix the scale residue r mod P. Write T_W for the winning shape sum and m_i for its ith positive wheel-admissible translation (smallest first). For any competing eligible word of sum T, write n for its least admissible translation. These numbers do not change along the residue ray: each wheel only sees the scale and translation modulo its prime. Also T−T_W is a positive integer by the [eventual-template census](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md). The local CRT list repeats under translation by P, so
```
m_k ≤ m_2 + (k−2)P.
```
For a given scale s≥13P(k−1)+1, set s'=s−13P(k−2). This is on the same residue ray and is ≥13P+1. At s', the verified two-packet law gives 2s'(T−T_W)+26(n−m_2)>0. The margin at s against translation k is at least that same margin:
```
2s(T−T_W)+26(n−m_k)
 ≥ 2s'(T−T_W)+26(n−m_2)+26P(k−2)(T−T_W−1).
```
This proves strict outranking simultaneously for all k. On the fully divisible scale s=13P(k−1), every eligible translation is a positive multiple of P, so m_k=kP. Word 155 has minimum sum 25, and word 598 has sum 26 and least translation P. Their span difference is 2s−26(k−1)P=0, proving sharpness.

**Boundary-state connection.** The [nine-shape dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/6e4afd08a0c3b3b325893eb0226d2e3d9147be1a/abstract-concepts/wheel-scale-lower-envelope-shape-basis.md) preserves a minimum, not an ordered list. For the first k ranks the necessary extra data are the ordered positive translations, with the whole CRT residue held fixed when moving between scales. The bound uses a single period per extra place, even when a residue class in fact has several translations per period. It concerns admissibility only, not occurrence on the prime tape.
