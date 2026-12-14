# Binary repetition of fixed triangle packets makes two-size exact score NP-complete

The [few-size decoder](https://github.com/eliottcassidy2000/each-problem/blob/114ec6aeda912eca873ad6a634e5b45ea1b61771/erdos-600/unit-score-exact-few-fiber-sizes.md) is polynomial for fixed alphabet on an explicitly listed base forest. The newer [alphabet hardness](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) requires many leaf copies precisely because its base is explicit. There is a sharp representation distinction: allow **binary repetition counts for identical fixed triangle packets in the base**, and exact remote score becomes NP-complete even with physical sizes {1,2} and an independent eligible graph. The input lists the movable sites and their binary packet counts, not all the repeated frozen sites or edges.

## A pure unary score isolates the representation change

Attach m disjoint private pairs of frozen size-one sites to a movable size-two center v. Each pair, with v, forms one triangle packet. The underlying base is cap one; there are no edges between different movable centers. Expand physical fibers and permit unit signs x∈{−1,0,1} at v. Its page triangles remain legal at the next cap for every sign (the center size stays in {1,2,3}). Its exact score contribution is 2m x because the two frozen neighbors per packet have size one. An isolated movable site contributes zero to score and contributes its sign to balance. Thus huge original weighted degrees are obtained with no large fiber size and no interactions between movable sites.

## Parsimonious reduction from Subset Sum

Given positive integers a₁,…,a_n and target T with 0≤T≤Σa_i, choose a radix C>2Σa_i+T+4. For item i create two centers with packet counts m_(i,take)=C^i+a_i and m_(i,skip)=C^i. Write A for the sum of all 2n packet counts. The goal score is
```
2(A − Σ_i C^i − T).
``]
In the deficits u=1−x∈{0,1,2}, this is
```
Σ_i C^i (u_(i,take)+u_(i,skip)) + Σ_i a_i u_(i,take)
   = Σ_i C^i + T .
```
There is no carry in the low digit or any item digit: the low sum is at most 2Σ a_i<C and each item digit is at most four. Hence each item has exactly one deficit one, and the other deficit zero. The low digit then says that the chosen takes sum to T. Each pair of signs is (0,1) in one order, so the sum of the item signs is n. Add n isolated movable sites of size two. The required total balance zero forces every isolated sign to be −1, so there is exactly one balanced move per subset solution. Verifying a move uses only the listed signs and binary weighted sums, giving membership in NP. If T is outside its possible range, a fixed NO instance suffices.

The integers C^i have polynomial bit length, and the number of explicit movable sites is 3n. Expanding the base packets, however, could take exponentially many vertices. The conclusion therefore **does not** refute the explicit-base fixed-alphabet theorem, and it does not claim hardness of unrestricted Erdős #600. It identifies a distinct source of arithmetic hardness: large unary coefficients encoded as repeated neighborhoods, even when all movable fibers are physically the same size.

For comparison the [repeated-profile integer ledger](https://github.com/eliottcassidy2000/math/blob/e6329a910cdd70c0bcd3729e2a034da55dcdf08f/research/erdos600_exact_score_repeated_forest_grammar_fixed_parameter_20261214.md) is fixed-parameter tractable in the number of rooted production types. The item digits here use many such types. This explains why sharing the numerical alphabet is much weaker than sharing the recursive production rule.

If the variant permits frozen fibers of size two, the same construction uses a **singleton physical alphabet**: set both frozen packet vertices to size two. Every original physical edge then has two pages, the unit resize preserves the raise to cap three, and the unary score coefficient is 4m rather than 2m. Scale the target by two. The two-size statement applies even when frozen private pages must be size one.

[Exact replay](./erdos600_succinct_base_two_sizes_independent_exact_score_replay_20261214.js): the deficit equations and sign sum matched direct subset enumeration on 120 instances, checking 1,891,512 ternary center assignments.
