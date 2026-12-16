# The two alternating-wheel sampling laws become exponentially distinct

Use the [exact local gap/start moments](https://github.com/eliottcassidy2000/math/blob/0485115e7cb5f488e4af894c63f62aacbd47d2b6/research/gilbreath-alternating-wheel-joint-phase-moments.md). For an alternating band of 2m entries, let U choose uniformly among admissible gap phases, and J choose a uniform admissible (gap,start) pair and forget the start. These are distributions on the same finite wheel. All primes p≤m contribute a deterministic gap. For m<p≤2m put j=p−m. The local positive weights w have multiset {1,1,2,2,...,j−1,j−1,j,p−2}, of size 2j and sum j²+p−2. CRT makes the two laws products, with each local likelihood ratio L_p=w/(mean w).

For any fixed real r>0 put L=J/U. Then
    log E_U[L^r] = (m/log m) [r log 2 − log(r+1) + o(1)].
In particular the same-gap collision probability under J, divided by the probability under U, is
    exp((log(4/3)+o(1)) m/log m).
At r=1/2 this is the Hellinger affinity between J and U. Consequently
    1−TV(J,U) ≤ exp(−(log(3/(2√2))+o(1)) m/log m).
So the 55/392 versus 1/12 bias seen at eight entries is the start of an exponentially stronger distinction, not a bounded correction. For any sampling test the optimal equal-prior error is half the overlap 1−TV. The statement is about wheel phases, not actual prime frequency or Gilbreath's conjecture.

**Proof.** The local moment is exactly
    (2j)^(r−1) [(p−2)^r+j^r+2 sum_(d<j) d^r] / (j²+p−2)^r.
Choose a fixed η in (0,1) sufficiently close to 1 that 2η>1 and η(r+1)>r. On j≥m^η, the j² term dominates p−2 uniformly, and the main power sum is 2j^(r+1)/(r+1) with relative error O_r(1/j), by integral comparison. The singular contribution (p−2)^r is likewise uniformly smaller. Each such moment tends uniformly to 2^r/(r+1). The exceptional interval j<m^η contains at most m^η integers. Each local L_p lies between 1/(2m) and 2m, since all weights lie between 1 and 2m. Its log moment is O_r(log m), so the total exceptional contribution is o(m/log m). By the prime number theorem there are (1+o(1))m/log m middle primes. Logarithms add by CRT and give the formula. The affinity bound uses min(U(g),J(g))≤sqrt(U(g)J(g)) pointwise, and the collision ratio is exactly E_U[L²].

**Structural read.** In a typical middle-prime packet the uniform-gap normalized weight approaches the uniform law on [0,2]; choosing a start instead size-biases that same law. Only the shared-gap moment is multiplied across primes. Selecting different gaps per start would erase precisely this coupling. This is a sampling analogue of keeping the named join in the [8×8 Sudoku/tournament matrix](https://github.com/eliottcassidy2000/math/blob/1bff59c1e144898e5ad23fa24e2044d002ef0760/research/sudoku-tournament-20-32-52-64-one-mark-multiplication.md), not an equivalence between the problems.
