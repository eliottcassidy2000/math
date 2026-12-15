# Signed idempotents, squareclasses, and square sieving along a marked rail

This extends the [two-sided Collatz rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md), the [2,4,6,8 sandwich chart](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), and the [translated recurrence of square tests](https://github.com/eliottcassidy2000/math/blob/77a14e859808118ac28fcdaae26769524704ea93/research/fermat-offset-translated-square-table-correlation-sieve.md). The rail uses a multiplication, not a translation. None of the following forces a second Fermat orientation.

## The correct CRT wall is 2h

Let h>1 and m be the odd part of h²−1. For a true Fermat offset, write M=S², b²=1+2Mh−h². Then (b/S)²=2h mod m, and h²=1 mod m. The marked element h is precisely the CRT choice of +1 on the odd part of h−1 and −1 on the odd part of h+1. Thus both side gates together are exactly the existence of a root of **2h**, not necessarily a root of either global constant +2 or −2. Modulo 21 at h=8 the required wall is 16, with root 4; both constant walls fail. Modulo the full odd part 63 the same 16 works.

At h=2 and 8 this twisted wall is an integer square (4 and 16), so the neighbor test passes. At h=4, the actual twin-prime center among these three, 2h=8 is nonsquare mod 5 and the test fails. This makes the sandwich controls separate, rather than reproduce, primality. More generally h=2t² automatically passes both odd neighbor gates. At arbitrary two-sided rail depths j,k impose t divisible by 2^j·3^ceil(k/2). Independently impose t=2 mod 7 and t=4 mod 11. Then h−1 has the forced plus prime 7 and h+1 the forced minus prime 11, yet the twisted wall is still (2t)². Each side valuation can be prescribed at any positive depth by taking the unique Hensel lift in t and avoiding its one further lift, since the derivatives are units at the selected roots. This is an infinite family of *local* witnesses at every prescribed depth, never a global-sign repair or a full conic solution.

The rail h→3h/4 multiplies its rational squareclass by 3. Starting with h=2t², one legal step gives h'=6(t/2)²; two steps give h''=2(3t/4)² when 16 divides h. At the intermediate class 6, the wall 2h'=3(2·t/2)² requires 3 to be a square at every odd prime of h'²−1. For an intermediate h'=6w² with w odd, h'−1≡5 mod12 and h'+1≡7 mod12 already fail the corresponding aggregate character. With w even a bad prime can still hide in an even power: w=2 gives h'=24 and h'+1=25, with 3 nonsquare at 5. The two-step factor is 9/16, a square; changing the unit by an extra square dyadic factor gives 9/4 only as an arithmetic normalization. The [older matrix chart](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md#1-where-35-and-94-occur-in-the-size-five-board) instead gets 9/4 from the six off-diagonal slots against four diagonal tags in each factor. Neither calculation transfers an algorithm or a complexity exponent.

## Require a whole rail packet to survive, not just one address

Fix j forward and k backward steps, and set D=4^j3^k, t=j+k+1. On a length-H window of starting offsets, the count that both have that rail and solve the full square equation at **every** offset in it is
```
O_t((1+H/D)^(1/2^t)),
```
uniformly in the Fermat rung and window. For one step beyond the initial address the exponent is 1/4, while pricing only the existence of the rail leaves the previous exponent 1/2.

Write h=Du and h_i=a_i u, a_i=4^(j−i)3^(k+i), −k≤i≤j. The t tested polynomials are Q_i(u)=F−(a_i u−M)², F=M²+1. Outside primes dividing 6F and the fixed integers 4^d−3^d for 1≤d≤t(t−1), their products over all nonempty subsets are not squares even over the algebraic closure. To see this, let α,β=M±√F. Both are nonzero and distinct. Assign to Q_i the oriented edge α/a_i→β/a_i, with common multiplicative edge ratio β/α. Each starting vertex is distinct, as is each ending vertex, by the order restriction on 3/4. A subset could have all root multiplicities even only by containing a directed cycle, including a possible reciprocal pair. That would give (β/α)^l=1 for some 2≤l≤t and, from adjacent edge indices, β/α=(3/4)^d with 0<|d|≤t−1. This contradicts the excluded prime set. This argument permits individual collisions between roots.

Expand the simultaneous square indicator by quadratic characters and use the [multiplicative Weil bound](https://people.cs.uchicago.edu/~laci/HANDOUTS/weil.pdf) on the nonempty products. Zero roots alter at most 2t residues. The occupied count is p/2^t+O_t(√p). In [Gallagher's larger sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf), its reciprocal gives 2^t log Q−O_t(1) in the denominator before subtracting the logarithm of the u-window length. Primes from the fixed 4^d−3^d bank have bounded cost depending on t. Primes dividing F have uniformly bounded cost Σ log p/p, since ord_p(2) is the Fermat order 2^(r+1) and hence each such prime is larger than 2^(r+1), whereas log F=O(2^r). With X=1+H/D, choose Q=C_t X^(1/2^t) to get the asserted bound. This is a conditional count of whole packets, not a claim that actual offsets are closed under the rail.

## The genuine periodicity of the resonant extra lift

For a fixed odd ℓ put ord_ℓ(2)=2^s w with w odd. If w>1, no Fermat scale M_r=2^(2^(r−1)) is ±1 modulo ℓ. If w=1, the minus phase appears only at r=s, and the plus phase begins at r=s+1. In the plus phase a=v_ℓ(M_r−1) is constant because each rung squares and M_r+1 is a unit. Thus all later changes of the extra root depth are due to the marked offset, not an ever-growing baseline valuation.

Fix h with v_ℓ(h−1)=a and begin at r₀=s+1. For d≥1 the extra factor pays at least a+d digits exactly when
```
M_r = (h+1)/2 mod ℓ^(a+d).
```
The principal-unit group at this precision has order ℓ^d and M_r₀ generates it by LTE. Write the right side as M_r₀^w_d in that group; w_d is a unit modulo ℓ^d. As M_(r₀+j)=M_r₀^(2^j), the lift condition is exactly 2^j=w_d mod ℓ^d. It is either empty or a single return class modulo ord_(ℓ^d)(2), not a periodicity inferred merely from ℓ mod 8.

At ℓ=17 and h=35, a=1 and M₄=256. At d=1 the condition is 15·2^j=1 mod17, hence j=3 mod8. The order lifts to 8·17^(d−1) because v₁₇(2⁸−1)=1. At every d the required exponent is reachable: its reduction already lies in the subgroup generated by 2, and order lifting makes that subgroup the full preimage of its first-level subgroup. Thus this marked extra digit genuinely starts with an eight-rung return and then grows by factors of 17, rather than staying Bott-periodic. It is a one-prime control, not a full offset claim.
