# Exact optimum for the five-symbol, even-head / odd-tail parity sector

For an n-letter half-gap word on {1,2,3,4,5}, fix the left exit register and the total span. Among parity patterns with an even first entry and all other entries odd, the exact largest fiber is the maximum coefficient of
```
1 + z sum_{a=0}^{t-1} (1+z+z²)^a,  t=n−1.
```
It is attained by the register (2,1,...,1), or its letter reflection with first 4. [The polynomial and its canonical register](https://github.com/eliottcassidy2000/math/blob/eba56778f4c4cea0ce1b5fa397ec481f947af51c/research/riemann-gilbreath-five-symbol-exit-fiber-ternary-growth.md) were known; the result here optimizes over **every** register in this parity sector at every length. Other parity patterns remain open for the global five-symbol optimum.

## Noncanonical registers lose the entire longest ternary suffix

Reflection in 3, i.e. replace each letter x by 6−x, preserves every register entry except the first and reverses the total-span choices. So take first entry 2. Write the odd suffix as 1+2u, u_i in {0,1,2}. By the prepend formula, each later register entry y is 1 or 3. The first of these is |2−(1+2u_0)|. Then the next transition is y' = |y−2h|, where h is the corresponding left apex of u.

Before the first 1 in u, the prefix is even. For h in {0,2}, the update y→|y−2h| determines h uniquely given y and y', and the divided left apices recover that prefix by binary Pascal inversion. The first u_0 is also determined if it is not 1. At the first 1 in u, its newly formed apex is odd by Pascal parity (previous entries even and the last coefficient one), hence equals 1. If that first 1 is at u_0, the first y equals 1 directly. Otherwise its arrival forces y'=1 whether the preceding y was 1 or 3. At every later prefix, h is 0 or 1: height 2 in a cap-two triangle forces both ancestors even and therefore the entire contributing base even, contradicting the retained first 1. So y cannot become 3 again.

Consequently, a noncanonical register has at most one all-even u, and no u whose first 1 is at position zero. For each possible later first 1, the preceding prefix is uniquely fixed, so its pinned-span fiber contributes at most the central trinomial coefficient C_a of the free suffix length a. In particular, uniformly in the chosen span its size is at most
```
1 + sum_{a=0}^{t-2} C_a.
```
For t>=3 this is at most C_(t−1), which is already one term in the canonical polynomial's maximum. To see the bound, C_0=C_1=1, C_2=3, and C_(a+1)>=2 C_a for a>=1: the adjacent coefficient of (1+z+z²)^a is at least C_a/2 by the one-step convolution recurrence. Induct from C_2=1+C_0+C_1. At t=1,2 the same bound gives respectively 1 and 2, also attained by the canonical polynomial.

This refines the size of the exact exit quotient on synthetic integer tapes. It does not characterize actual prime-gap fibers or show integer overflow from parity.
