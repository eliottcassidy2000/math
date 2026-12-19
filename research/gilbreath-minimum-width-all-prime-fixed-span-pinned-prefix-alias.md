# Minimum-width all-prime Gilbreath alias at fixed span from 2

Compare two increasing rows sharing a genuine initial prime prefix of length k≥2 and the same final prime y, with two appends total. The penultimate entries are odd primes x,x+2, both below y. We require the entire comparison sign/equality profiles and parity arrays to agree, and the apices to be 1 and 3. **Minimum total width: six.**

Witnesses (each row on the left corresponds to the row on the right):
```
2  3  5  7  17  23      2  3  5  7  19  23
1  2  2 10   6          1  2  2 12   4
1  0  8  4              1  0 10  8
1  8  4                 1 10  2
7  4                    9  8
3                       1
```
The fixed span is 21. In both arrays every entry's parity agrees with the corresponding entry; all ties and signs agree as well. Both rows skip primes after 7. This complements the [one-append all-prime sieve](https://github.com/eliottcassidy2000/math/blob/bd1eb338d2a78b5549974b8383bd22e168cf3225/research/gilbreath-all-prime-one-append-alias-through-10000-prefixes.md), where the span varied, and the [moment-pinned consecutive-window witnesses](https://github.com/eliottcassidy2000/math/blob/61cfe08a7986d92fa91e2019559278d8066ec798/research/littlewood-gilbreath-moment-pins-exact-lattice-criterion.md), which did not start at 2.

## Why width four and five cannot work

On a fixed comparison sheet all entries are integer linear in the top row. An equality may be assigned either sign in both rows since its difference is zero in both. The coefficient of a selected top entry is a signed sum of the paths to the apex, so its parity is the ordinary Pascal coefficient. For the penultimate entry at width five there are four paths. Moving it by two therefore changes the apex by a multiple of four, not two.

At width four the common prefix is 2,3. The apex is `||y−2x+3|−(x−4)|`. For the branch y−2x+3>0, the same strict signs at both inputs give a change of magnitude six. A shared tie there is impossible since the expression changes by four. On the negative branch, since y>x+2 and all the candidates are odd, the apices are y−x−1 and y−x−3. Getting 3 and 1 forces y=x+4, and the strict negative branch forces x>7. Three primes x,x+2,x+4 with x>7 cannot occur, by reduction modulo 3. There is no additional case from the outer absolute value: on the negative branch its argument is negative at both inputs, and a shared outer tie on the positive branch cannot occur since the argument changes by six.

A bounded companion search used k≤1300, twin starts among the first twelve candidate primes following the prefix, and final primes at offsets 2 through 29 after the twin start. Comparing the two added edge signs first, then the two fixed-endpoint edge signs, left 2,604 endpoint tests and 11 witnesses. The exhibit and the minimum-width proof do not depend on this search.
