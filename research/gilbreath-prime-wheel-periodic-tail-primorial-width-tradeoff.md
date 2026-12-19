# Periodic prime tails must pay a primorial in the number of blocks

Let L>r≥1 and suppose a strictly increasing prime window has L entries, all greater than B=floor(L/r). Suppose its gaps repeat with period r over the window. Let H be its total span. Then
```
H ≥ (B−1) · ∏_(p≤B) p .
```
Indeed write its first B full blocks as n+iP+a_j for 0≤i<B and 0≤j<r, where P is the positive period pitch and a_0=0 is the first named offset. For any prime p≤B not dividing P, just the named lane j=0 runs through all residues modulo p. Some entry would be divisible by p and greater than p, a contradiction. Thus the indicated primorial divides P. The first and last starts of those full blocks are separated by (B−1)P. This uses one lane and holds regardless of the other offsets.

By the prime number theorem the primorial equals exp((1+o(1))B). In particular, a polynomial span H≤L^C for fixed C forces B≤(C+o(1))log L if B tends to infinity. Hence any periodic description with polynomial span must have period width at least (1/C−o(1)) L/log L; bounded B already requires r of order L. This rules out using a fixed-width repeating backbone to replace the synthetic [linear-height collar](https://github.com/eliottcassidy2000/math/blob/2512a08fe996faac4aa85dbd2510fb508d5cd778/research/gilbreath-prime-prefix-linear-height-one-coordinate-alias.md) with actual consecutive primes at polynomial span.

For finite pitch the [exact cyclic-gap test](https://github.com/eliottcassidy2000/math/blob/9128a241289f10dcd3d80112200d1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md) of all named offsets can be strictly stronger. Here the gain is a uniform global lower bound with growing r. No claim about aperiodic tails, prime gaps of the real initial segment, or the full Gilbreath conjecture follows.
