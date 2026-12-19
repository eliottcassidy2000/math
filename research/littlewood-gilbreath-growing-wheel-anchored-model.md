# An expanding prime wheel with an eventually unit Gilbreath wall

## Result and scope

There is a single dependent infinite Cramér-style gap model, not a separate model for each height, that activates every odd prime, keeps all activated residue constraints simultaneously, has a Cramér-scale almost-sure gap cap, and eventually has wall value 1 after prepending a single gap 1. The wheel modulus at time i can be the largest initial odd primorial not exceeding (4+log(i+1))/2. The wheel constraints live on a random profinite translate of the integer tape. Neither the translate nor the labels are asserted to be actual consecutive primes.

The fixed-wheel model of [Neményi](https://github.com/eliottcassidy2000/math/blob/4888db6095d9d76b88634ca073c2e101658fb8a0/research/nemenyi-gilbreath-fixed-wheel-dependent-random-model.md) is the starting point. The [finite-view obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/f877325114429d41f3853d46bf4caf15b5b36b25/abstract-concepts/gilbreath-actual-prime-adjacency-finite-view-ambiguity.md) explains why matching the wheel need not match an actual next prime. Here the new point is to carry a backward conditional bound through all future activations, and then separately recover the eventual unit wall from the normalized array.

## Construction

Write L_i=4+log(i+1), q_i=2/L_i, v_i=1−q_i. Choose nested odd squarefree moduli M_i, e.g. the indicated initial odd primorial (allow 1 before the first activation). At step i the previously active coordinates are the previous step's output; lift them to the newly activated prime coordinates independently and uniformly, without changing any old coordinate. Call the lifted state s. Sample a_i≥0 with geometric proposal q_i v_i^a conditioned on s+2(a_i+1) being a unit modulo M_i. The new state is that residue. There is no extra exclusion on the input state at a new prime during activation itself.

These are consistent residues on one additive profinite translate: for each odd prime p, its coordinate before any gaps is the lifted residue at activation minus the sum of preceding even steps, modulo p. For every site entered after activation, its p-coordinate is nonzero. New coordinates may equivalently be sampled from independent uniform starting residues and disclosed at activation, since earlier gaps did not inspect them.

## Conditional escape, including later activations

For every i, v_i^{M_i}≥e^(−2) because log(1−q_i)≥−2q_i. Write b=e², U_i=φ(M_i). The geometric residue masses q_i v_i^c/(1−v_i^{M_i}), 0≤c<M_i, are within ratio b. The acceptances Z_i(s), sums of U_i such masses, are within ratio b and are ≥U_i/(bM_i). Every output class has conditional probability between 1/(bU_i) and b/U_i, regardless of input class; the same bounds hold for the unconditional output distribution.

At a nonactivation step i, the input unit distribution thus has ratio at most b². Conditional on a specified output t, the reverse gap weights are q_i v_i^a times π_i(s)/Z_i(s), for the compatible input s=t−2(a+1). These multipliers have ratio ≤b³. Future gaps, even past a modulus change, only mix these backward laws: conditional on the present output, subsequent lifts and transitions are fresh. Earlier gaps only mix the forward laws. No backward estimate is needed at the activation steps themselves.

In either direction the allowed classes include a consecutive pair: modulo every odd p dividing M_i one can find two units at distance 2, and CRT combines them. Pick its representatives c,c+1 with 0≤c<M_i, allowing the second to wrap at M_i. On the disjoint pairs (c+kM_i,c+1+kM_i), a set containing no consecutive integers must miss the smaller mass. Sum the geometric weights of those smaller masses and divide by the upper bound for total weight over U_i classes. This gives an escape probability at least b^(−4)/U_i, hence ≥b^(−4)/M_i, at all nonactivation steps with M_i>1. Forward weights actually permit this even on activation steps. The trivial M_i=1 model also has an elementary positive escape, but the finitely many such indices may be omitted in the stated example.

## Tower and the gap cap

Use the deterministic shadow, separation, and description-count lemmas of [Chase–Hunter–Tao, §§3–4](https://arxiv.org/html/2607.08712v1), in the two-sided form used in the fixed-wheel note. For any fixed attained tower with values at most D, select the left or right shadow containing at least half the nonactivation indices. Each selected endpoint is constrained to a 2-separated set given the earlier values in its reveal direction. Sequential conditioning therefore bounds the probability for this fixed tower, without conditioning on a cap event. For a bad apex on the event that all first n inputs are ≤D, take the union over at most 2^D binom(n+D,D)^2 towers of complexity at most D. Since there are O(log log n) activations, the product bound is exp(−c n/log(n+2)). The tower count for D=O(log²(n+2)) is exp(O(log³(n+2))).

The probability that some input among the first n exceeds D is ≤b n max_{i≤n} M_i exp(−2D/L_n). Set D=10 L_n²; the bound is summable, as is the tower bound. Borel–Cantelli proves both the almost-sure gap cap and eventual {0,1} normalized apex.

## Why the distinguished wall actually reaches 1

Let h_n denote the apex formed by the first n normalized labels a_1,…,a_n. Given the earlier labels, the event h_n=0 restricts a_n to a 2-separated set by endpoint separation, so h_n≠0 has conditional probability at least c/log(n+2) at nonactivation times. The sum of these lower bounds diverges; iterated conditioning shows h_n≠0 infinitely often almost surely, hence h_n=1 infinitely often once the apex has cooled.

Prepend a single gap 1 to the positive even gaps 2(a_i+1). If w_0=1 is that first gap, the wall obeys w_n=|w_(n−1)−2h_n| for n≥2, since the additive +1 has vanished from the adjacent bulk triangle after its first difference. All w_n are positive odd. Once bulk apices are 0 or 1, a 0 leaves the wall unchanged, and a 1 lowers it by 2 if it exceeds 1 and otherwise leaves it equal to 1. Infinitely many 1's therefore make the wall eventually and permanently 1. This allows early failures and does not establish the prime-2 conjecture.

The pertinent real-prime test is not more fixed shapes but whether enough named endpoints of a would-be bad tower admit deterministic exclusion after their true neighbors are fixed. A profinite phase and a residue-admissible destination give no guarantee that the gap is the first-prime successor.
