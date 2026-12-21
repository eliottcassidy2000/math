# Odd-prime-only terminal height readout needs a growing prime bank

For the split ternary timer p=3,e=1, [Lagrange](https://github.com/eliottcassidy2000/math/blob/9d7f0a277a20439df413a4df57102ce5800e5175/research/lagrange-split-ternary-height-from-sylow-two-size.md) showed that the Sylow 2-order alone recovers height. The **entire odd part** also recovers height, but **no fixed finite set of odd prime valuations** can do so. More exactly, for any integer B≥9, reading all heights
     
    1 ≤ T ≤ 6B−18

injectively requires exactly π(B) distinct odd-prime valuations, where π(B) counts prime exponents up to B. This is a sharp finite read budget; the primes read can, and generally must, exceed B.

## Reduce height separation to a multiplicative-order cover

Use [Shannon's six terminal products](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) and the [exact adjacent size ratios](https://github.com/eliottcassidy2000/math/blob/1c7a7fb1e12f60cd6e15bda7741c0f3ca352c75f/research/heraclitus-split-ternary-terminal-log-order-parity-law.md). At an odd-to-even step, the odd part of the ratio is exactly 2^n−1, where writing T−2=6q+j gives n=q+4 if j=1,3 and n=q+5 if j=5. At T=1→2 the exceptional ratio g₄/g₃ also has odd part 2⁴−1. At every even-to-odd step the ratio is one square group's size, whose odd part is divisible by 3. All these ratios are integers. Therefore every individual prime valuation is nondecreasing, and separating each adjacent pair is equivalent to separating the whole interval. In the prefix ending at T=6B−18, the odd-step labels run through all 4≤n≤B: the last j=3 step supplies n=B and no j=5 step supplies anything larger. So the entire odd part strictly increases, and an odd-prime bank must meet every Mersenne support {l prime : l divides 2^n−1} in that consecutive interval.

For any odd prime l this is an exact divisibility condition: ord_l(2) divides n. For a prime exponent r≥5, every divisor l of 2^r−1 has ord_l(2)=r (order 1 would divide 2−1). Thus distinct prime exponents require disjoint read primes, with at least one read prime per such r. The two remaining tests n=4 and n=9 require disjoint read primes as well: their multiplicative orders are in {2,4} and {3,9} respectively, disjoint from every prime r≥5. This proves the lower bound π(B), with no primitive-divisor theorem needed.

For sufficiency read 3 and 7 (orders 2 and 3) and for each prime exponent r in [5,B] choose any prime divisor of 2^r−1. An even-to-odd transition changes the 3-valuation. An even n is covered by 3, a multiple of 3 by 7, and every other n≥4 by a prime divisor r≥5 of n and the corresponding chosen prime read. Hence each adjacent pair is distinguishable with this bank. The connection to Zsigmondy is precise but modest: at prime exponents, novelty of the order is forced already by prime order, and that alone certifies cost growth without asking for a primitive divisor at every composite exponent.

The input-to-output read separation contrasts with timing collisions but is not a bound for arbitrary automorphism towers. The entire odd part has logarithm T³/216+O(T²) in base two, by subtracting Lagrange's Sylow-2 cubic from the full-size cubic.


### The same budget if stopping time is given for free

Use the [verified timing collisions](https://github.com/eliottcassidy2000/math/blob/ba2a2117e3e7505b00b3e81f2c3499a7e1ea83f0/research/euclid-split-ternary-terminal-fingerprint-and-timing-collisions.md) at T=6q+3 and 6q+4, q≥1. Their odd ratio is 2^(q+4)−1. Thus every exponent 5≤n≤B is already tested by an equal-time pair in the prefix. For this version replace the lower-bound test n=4 by n=8, whose possible orders 2,4,8 are disjoint from those for n=9 and from all prime exponents r≥5. All tests lie within the prefix when B≥9. The exact lower bound is still π(B); the original upper bound does not need the timing input.
