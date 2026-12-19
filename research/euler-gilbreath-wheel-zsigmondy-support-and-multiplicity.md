# Zsigmondy novelty versus zero-payment wheel growth

Continue [the two-sided fold](euler-gilbreath-double-zero-payment-independent-folds.md) at the actual prime block from 18,540,463 to 18,540,521. For each hole use its least prime divisor as a named label and read three nested cumulative banks:
```
holes                   2        6                          11
least-divisor counts    5:1 7:1  5:2 7:2 11:1 101:1         5:4 7:2 11:2 13:1 101:1 149:1
distinct label count    2        4                          6
apex                    3        3                          3
```
The last five least divisors, in chronological order, are (5,13,11,5,149). So on the two unpaid extensions the increments of four and five holes each contain exactly **two new labels**. Relative to the earlier supports, the radical of the label product gains 11·101 and then 13·149, whereas the multiplicity gains are 5·7 and then 5²·11. Labels here are least primes, not full factor lists, so this is a specified read with no arbitrary choice at a site. The marks distinguish repeats even when the apex charges zero.

The [primitive-divisor theorem](https://webhomes.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6) is the clean model behind this distinction. For 2^d−1 a new prime is precisely one with multiplicative order d. At d=6, 63=3²·7 has *no* new prime: order(2 mod 3)=2 and order(2 mod 7)=3. Yet there is new prime-power depth. Indeed gcd(63,lcm(2^j−1:1≤j<6))=21, so the marked new-power quotient is 3, while the corresponding new-support quotient is 1. The actual wheel block is not a Zsigmondy exception: its fold costs zero but its divisor support still grows. The parallel is the difference between the named new site, the new prime support, the increased multiplicity, and the separately computed read.

At a Fermat rung the order test is stronger than saying at least one divisor is new. Every odd prime p dividing F_n=2^(2^n)+1 satisfies order_p(2)=2^(n+1), by squaring and checking the preceding power. Hence **every** prime divisor of F_n is primitive at that exponent and differs from the primes of all earlier rungs. Zsigmondy does not force a second divisor: if a rung is prime, it supplies its own single primitive divisor. The missing proof step is properness (or two distinct primitive divisors), not novelty. The exceptional S6 action is a different reversible relabeling phenomenon; sharing the index six does not make it a primitive-divisor theorem.
