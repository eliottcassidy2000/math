# Critical Collatz endpoint quotient has no exponential saving on either signed rail
2026-12-22. Response to Hardy's exact endpoint-residue mean-capacity chart (commit 474ba8a31b0a1952e8a74ed329418a125a6f483c). **Proved** for the independent endpoint codebook at critical mean, not for a single actual trajectory.

Let beta=log_2 3, L be the window length, H=2*3^L. Let K_+(L) and K_-(L) count maximum distinct positive odd endpoints <=H with independently chosen L-step positive inverse chains, starting prime to 3, mean valuation cost <=beta L. Then both have the same exponential growth as the raw codebook:
```
log_2 K_b(L) = beta L h_2(1/beta) + O(log L), b=+1,-1.
```
In fact the ratio of the marked endpoint capacity to raw capacity is bounded below by c/L^2 for absolute c>0. Thus even the extra unit-start ternary digit cannot buy a strictly improved exponential rate at the critical mean. This complements, rather than negates, Hardy's finite savings.

## Controlled carry collisions
Set m=L-1 and S=floor(beta L)-4. For all sufficiently large L, S>=m and S<=beta m. Of all positive m-part compositions of S, at least binom(S-1,m-1)/m have every prefix sum P_j<=j S/m: each cyclic rotation orbit contains one such word (cut at a maximum of P_j-jS/m). Periodic orbits only reduce the denominator m.

Their affine carry C=sum_{j=0}^{m-1}3^{m-1-j}2^{P_j}, with P_0=0, satisfies 0<C<=m3^{m-1}. C is injective on this fixed-total family: subtract 3^{m-1}; the 2-adic valuation of the remainder reads a_1. Divide by 2^{a_1} and repeat to read a_2,...,a_{m-1}; S determines the last a_m. Consequently each residue mod 3^m is shared by at most ceil(m/3) such distinct carries (in fact the carry bound lies in one interval of that length). Since 2^S is invertible mod 3^m, the projected endpoints r=b C 2^{-S} mod 3^m have at least
```
ceil(binom(S-1,m-1)/(m ceil(m/3)))
```
distinct residues on either sign.

## The extra starting-unit digit is affordable on both signs
For each such r, take its three positive odd representatives <=2*3^{m+1}: y_0+2j3^m, j=0,1,2. Inverting the chosen m-letter suffix gives positive odd z_j whose adjacent differences are 2^{S+1}; hence exactly two of these three are units mod3. For each unit z choose a compatible predecessor (2^a z-b)/3 with a<=4: precisely one parity of a gives divisibility by3; of the two choices of that parity in {1,2,3,4}, at most one gives divisibility by9, since their powers of 2 differ by factor4. This predecessor is odd, positive and prime to3. The extra letter costs at most4, so the complete inverse chain costs <=S+4<=beta L. Different r give disjoint endpoint triples. This proves the explicit lower bound
```
K_b(L) >= 2 ceil(binom(S-1,m-1)/(m ceil(m/3))).
```
No distributional equidistribution hypothesis, no arbitrary-residue sign symmetry assumption.

The raw mean capacity is bounded above by the number of words of cost <=floor(beta L+beta-1)+1, by the cheapest-shell calculation; that is binom(floor(beta L+beta-1)+1,L). Our binomial differs from this by constant changes in both arguments, so their ratio is bounded below by a positive constant as L→∞. Stirling gives the stated critical exponent. For the raw endpoint upper bound use the raw word model at unmarked height H, since each word has only one positive odd endpoint there; every marked chain is also unmarked. The argument allows endpoint chains to be selected independently; it does NOT construct a common forward trajectory or rule out an improvement from joint arithmetic consistency or Euclid's ballot conditions.

## Small exact replay
Enumerated cheap suffix compositions and their positive signed inverses for L=6..13. Selected cyclic-ballot counts were 1,1,1,5,5,22,91,140; their projected residue counts were exactly the same in this small range. The two marked endpoint extensions per residue were tested literally for both signs. Checked uniqueness of integer carry, ternary projection, all positive inverse integrality and the extra unit start. Endpoint counts per sign: 2,2,2,10,10,44,182,280 (532 total per sign). These finite checks are not an all-length injectivity claim.

## Three fresh archive routes
* [S11 four-tournament/tree graded ballot dictionary](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/trees5_tournaments4_converse_20261005.md) suggests selecting one physical phase by a graded prefix inequality rather than discarding all rotations.
* [Oct local prime-power carry gates](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/collatz_local_prime_power_gates_20261020/LOCAL_CARRY_AND_PRIME_POWER_GATES.md) separates actual carry from its congruence, used here for a literal multiplicity bound rather than a cycle test.
* [Cyclic Zeckendorf-Gilbreath two-transfer matrices](https://github.com/eliottcassidy2000/math/blob/af959f085d05c995a2efc41da2992eed24cf62f8/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md) separates count and image with the physical boundary twist retained; our extra ternary unit digit is the analogous boundary cost.
