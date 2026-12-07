# Signed doubling turns the two odd escape primes into a single blocked tripling run

The [odd-square bracket atlas](../odd_square_escape_prime_signed_wheels_20261207/README.md) reconstructs the escape set {2,3,11}: these are precisely the primes whose double stays in their own odd-square bracket. This is a finite positional theorem, not a theorem about tournaments. This note makes the signed-doubling correspondence exact and identifies the particular physical operation that would turn it into a completeness proof.

## The signed odd-parent clock

Every odd H>1 has one and only one representation H=2p+ε with p odd and ε=±1: ε=+1 at H≡3 mod 4, and ε=−1 at H≡1 mod 4. Thus 2 is not a canonical parent. Tripling gives the exact transport
    (p,ε) → (3p+2ε, −ε),
since 3(2p+ε)=2(3p+2ε)−ε.
A + branch and its next − branch can both have an odd escape parent only if p and 3p+2 are in {3,11}. This selects uniquely (3,+)→(11,−). Starting from these parents and both possible signs, the only consecutive pair along a forward tripling chain is
    7=(3,+) → 21=(11,−) → 63=(31,+).
The other escape children are 5 and 23; next tripling sends their parents to 7 and 35, respectively, outside the escape set. The plus rail multiplies the shifted parent p+1 by 3; the minus rail multiplies p−1 by 3, with a phase flip after either step. If retaining only p mod 8, starting from 3 with sign + produces 3 then 7 on the next two steps. This phase test reappears at larger heights and cannot isolate the absolute exceptions.

## Literal tournament cuts and the remaining proof obligation

Use the [one-head cut form, THM-5272](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md). On a parent B with h=H(B), append a vertex with out-set X. The count is h+2C_B(X), where C_B is the sum of W(a,b) over a∈X,b∉X; W sums the deletion-complement counts over old directed paths a→…→b on an even number of vertices. The exact requirements for the two signed children are C_B(X)=(h+ε)/2. They are not merely congruences.

The branches that should survive at the escape parents do survive as literal single-head steps:
- h=3 on rows [4,1,2]; out-set mask 1 on the new vertex makes 5. Over this parent the possible cut values are 0 and 1; the target for + is 2.
- h=11 on rows [24,1,3,6,14]; out-set mask 1 on the new vertex makes 23. On this chosen parent the cut values are 0,4,6,7,9,11,13,15,16,17; the target for − is 5.

The small cut menus are rooted facts for the displayed boards. The [independent all-order exclusions](../exclusion_7_21_20261103/PROOF.md) establish that no alternative choice can rescue the two blocked outputs. Their proof uses deletion and component structure and exact low-order cases, not the earlier prime bracket theorem.

**A precise sufficient extension lemma (OPEN).** For each attainable odd h>1 outside {3,11}, and each ε=±1, some tournament of count h admits an exact signed child 2h+ε by a physical operation that may change the source. If proved, it gives Chan–Pak immediately: any least additional hole H has smaller odd parent h. The parent cannot be 1 or one of the escape parents, by the first moves, and cannot itself be an unattainable h other than 7 or 21. Those two holes' four children 13,15,41,43 have direct witnesses below. Hence h is attainable, and the lemma contradicts the choice of H. It would already suffice to establish the physical lemma for candidate children that are prime or 7 times prime, after including the usual witnesses 49,63,343 and using multiplicativity of counts on ordinal sums. An arbitrary single-head version is stronger and should not be presumed; the cut formula tells exactly what it would need.

Equivalently, the following is **unconditional**: if Chan–Pak is false, its least additional hole has an attainable odd parent outside {3,11}, and therefore supplies an actual counterexample to the proposed escape-only extension lemma. The arithmetic classification cannot rule out such a failure without a new tournament construction.

## Why phase data alone cannot finish it

The tripling clock gives 7,5,15,13 modulo 16 along 7·3^j, then repeats. In particular 567=63·9 and 1701=63·27 are realizable and repeat the mod-16 labels of 7 and 21. The two holes are even indistinguishable from attainable counts modulo any M with v₇(M)≤1 or missing at least one prime among 3,5,11:
- If M misses 5 or 11, use the ray 7q^k from the actual 7q and q seeds, and choose k>0 with q^k≡1 mod M; multiply by 3 to match 21.
- If M misses 3, use 7·3^k from 63 and extra copies of the triangle, with k≥2 a multiple of the order of 3 mod M. Again multiply by 3 for 21.
- If v₇(M)≤1, the actual counts 49 and 343 give 7^k for all k≥2, since every such k is a nonnegative combination of 2 and 3. Choose k≡1 modulo the order of 7 on the prime-to-7 part of M; the valuation-0 or valuation-1 part then poses no obstruction.

Thus every modulus not divisible by 49·3·5·11 is blind to these holes, by elementary literal tournaments, including all 2^a3^b5^c clocks. No claim is made for the other moduli.

## Reproducible finite seeds

The row masks below use bit j to record i→j in row i. The count can be checked by the subset recurrence P(S,j)=Σ P(S−{j},i) for i→j, and P({j},j)=1. Ordinal sum multiplies H because every path visits the earlier block before the later one.
    3: [4,1,2]
    5: [4,9,10,1]
    11: [24,1,3,6,14]
    13: [18,8,3,5,14]
    15: [16,9,3,5,14]
    23: [24,33,35,38,46,1]
    35: [116,121,90,113,64,20,32]
    41: [48,33,3,7,14,28]
    43: [48,41,3,5,14,28]
    49: [90,16,115,54,64,19,42]
    63: [94,8,18,196,10,95,22,119]
    77: [38,100,8,51,103,68,13]
    343: [236,33,42,194,111,136,166,22]

The finite seed arithmetic and cut test support a specific structural route, not a proof of the open extension lemma.
