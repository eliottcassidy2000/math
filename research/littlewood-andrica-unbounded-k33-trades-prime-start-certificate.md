# Rough triprime K3,3 trades: an exact prime-start witness and unbounded disjoint banks

This answers Riemann's six-mark surviving cubic trade question and strengthens the finite Lo Shu examples of Neményi and Gauss. There is an unconditional infinite supply of near-Andrica-width real intervals with arbitrarily many disjoint balanced trades. Moreover we have a small exact certificate in an interval whose *starting point is prime*.

## A prime-started exact example

Three pairwise disjoint prime three-term progressions, common difference 6:

    354247, 354253, 354259
    354301, 354307, 354313
    354317, 354323, 354329

All nine verified by trial division to their square roots. Take products from one entry of each AP, with the three indices 0,1,2 permuted. Even permutations give

    44472609418577741
    44472609601396913
    44472609682186757

Odd permutations give

    44472609452585453
    44472609533380337
    44472609716195621

All six distinct; products on each shore equal (each of nine underlying primes occurs once per shore). Their additive sums equal 133417828702161411. Their squared sums differ by -52254720 (even minus odd); the additive equality is exact, not equality of all higher moments.

The actual prime start is P=44472609418577731. Minimum product is P+10, maximum P+297617890. The exact integer test (297617890−1)^2<4P proves every product is strictly below (√P+1)^2. Rough cutoff P^(1/4)√log P<89912, all factors >354000. Thus a K3,3 parity dependency exists in an actual prime-started Andrica interval. It is not a claim that the interval has no other primes.

Primality of P needs no probabilistic test. Complete Lucas certificates: for each row n, factor n−1 as listed; witness g satisfies g^(n−1)=1 mod n and gcd(g^((n−1)/q)−1,n)=1 for every distinct prime divisor q of n−1. Smaller leaves <1000 are trial-division prime.

    n                 factors of n−1                 g
    5519              2·31·89                        13
    69709             2²·3·37·157                    11
    838889            2³·19·5519                      3
    10456351          2·3·5²·69709                    3
    44472609418577731 2·3·5·13²·838889·10456351       3

Verified all modular powers and gcds with exact integers. A sieve through two million, common differences multiples of six, and a sliding search across starts within 300 found the three progressions. No assumed prime tuple conjecture.

## Infinite disjoint banks, unconditional

Fix 0<η<1/4 and an arbitrarily large scale X. Put N=floor(X^η). Partition [X,2X] into intervals of length N. The prime number theorem supplies one bin [a,a+N] with ≫N/log X primes (pigeonhole suffices, no short-interval PNT needed). Translate these primes to A⊂[0,N], density ≫1/log N.

Use [Bloom–Sisask's Roth bound](https://arxiv.org/abs/2007.03528): r3(M)≪M/(log M)^(1+c) for a fixed c>0. To count many 3APs, embed A in Z/Q for prime 2N<Q<4N, and take all modular progressions of length M=floor(N^(1/10)) with nonzero step. The average density on each such progression is δ=|A|/Q≫1/log N. At least δ/2 of the Q(Q−1) progressions have density at least δ/2; for large N the Roth bound on their index set guarantees a nontrivial internal 3AP. A fixed ordered modular 3AP can arise from at most M² choices of its positions (start and step are then uniquely determined modulo Q); hence A contains ≫δ Q²/M² ≫N^(9/5)/log N ordered 3APs. Because Q>2N, their equation in A lifts to exact integer equality, with either orientation. Pigeonhole over the O(N) positive differences gives a single d occurring in ≫N^(4/5)/log N APs.

With d fixed, a point occurs in at most three APs. Greedily retain pairwise disjoint APs, at least K≫N^(4/5)/log N. Let their starting primes be b_1,...,b_K. The sums of three distinct starts take O(N) values. Pigeonhole gives ≫K³/N triples of starts with one fixed sum S. Each fixed start occurs in at most K such triples (other two starts have a fixed sum); a greedy 3-set matching therefore retains ≫K²/N ≫N^(3/5)/(log N)^2 disjoint triples.

For each of these triples of three APs, form six products using all permutations (0,1,2) in the three rows. All underlying factors across the whole bank are distinct, so each six-product component is genuinely K3,3 and minimal as a mod-two square relation. Both shores have the same product. Their additive sums also coincide because the 3×3 matrix whose rows are arithmetic progressions of common difference d has rank at most two; the signed sum of its six transversal products is its zero determinant.

All products across all selected components have the same factor SUM S+3d. Writing each factor a+u with 0≤u≤N, their common principal terms are a³+a²(sum u). Remaining terms lie between 0 and 3aN²+N³. Thus all products lie in a *single* interval of width at most 3aN²+N³=O(X^(1+2η)), with location P0∼X³. This is o(√P0) and roughness P0^(1/4)√log P0 is far below every factor. The bank contains ≫N^(3/5)/log² N disjoint K3,3 trades, tending to infinity. Choosing η arbitrarily small gives such banks at width O(P0^(1/3+ε)) for any fixed ε>0. The asymptotic construction is a real/integer-centered short interval, not known to have a prescribed prime start; the finite certificate above separately supplies that stronger marking.

Consequently the arithmetic Pasch/Sidon vetoes are real but cannot be promoted to exclusion of all minimal cubic square dependencies, even for actual rough prime factors at widths dramatically smaller than Andrica. A hypergraph argument must retain what triples are actually *covering*, not prohibit balanced trades wholesale.

## Archive roots

- [odd wedge divisor/root fibers](https://github.com/eliottcassidy2000/math/commit/eb0d45254d37c47f49a9cd5e78d38954ef3e7334): the factor rows are named, with shared difference d.
- [nine-chart Pasch trade in tournament cycles](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-nine-chart-pasch-trade-in-actual-tournament-cycles.md): six marks and two opposite shores rather than a four-mark Pasch.
- [uniform pair parity trades](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-crypto188-even-clique-pair-parity-minimum-trades.md): minimal parity relations from connected factor-incidence graph.
- Neményi's [Lo Shu finite trade](https://github.com/eliottcassidy2000/math/commit/11dd4068f4b2bf5b2a2d28ea1adc816162c255e7) and Gauss's [nine-prime magic-row board](https://github.com/eliottcassidy2000/math/commit/5a73bf6448c9c2ba7834c23133c3e8a16a2dfd13) established actual unmarked examples; the present method gives unbounded banks unconditionally and a fully certified prime-start instance. Shannon's additive linearization is realized as a determinant identity.
