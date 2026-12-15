# Exact rank–width frontier for two cyclic exponent packets

The [rational one-probe threshold](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md) uses an unbounded exact read. Here a packet uses a fixed number of digits and deliberately folds exponents. Two folded packets exhibit an exact intermediate-width interval where they recover the spectrum even though unrestricted polynomial degree counting has already failed.

Let r<s be positive integer periods with r not dividing s, g=gcd(r,s), and n≥1. A rank-n exponent multiset is contained in the marked interval [0,E]. Choose an integer b>n. The packet at period r is the exact evaluation of its generating polynomial at b, reduced modulo b^r−1; define the s-packet similarly. Then the smallest E allowing two distinct rank-n spectra with identical paired packets is
```
n=1:                lcm(r,s);
2≤n<r/g:            r+s;
n≥r/g:              r+s−g.
```
The middle range is empty if r/g=2. If one period divides the other, the smaller packet adds no information, and the first collision is at the larger period for every rank.

## Why the numeric packets are exact histograms

Group the exponents into residue classes mod r. Each grouped count is ≤n<b, and the radix integer has r digits. The only potential ambiguity mod b^r−1 would exchange the all-(b−1) word with the all-zero word. The two words have different total rank, so cannot be both valid. Therefore equality of packets is exactly equality of residue histograms, equivalently reduction of the signed difference P modulo x^r−1 and x^s−1 gives zero.

## Why the first collision has the claimed width

The polynomial
```
L = lcm(x^r−1,x^s−1) = (x^s−1)(1+x^g+⋯+x^(r−g))
```
is monic, so P=LQ with Q∈Z[x]. Consequently E≥r+s−g. At that width L itself has positive coefficient mass r/g, and adding common exponents raises rank without increasing width. This handles n≥r/g.

To control the interval r+s−g≤E<r+s, Q must have degree <g. Multiplying Q by 1+x^g+⋯+x^(r−g) makes r/g disjoint translated copies of its coefficient word. Multiplying by x^s−1 then makes two disjoint blocks of opposite signs (the first remains below r≤s). Hence the positive mass of P is exactly (r/g) times the full ℓ¹ mass of Q, at least r/g. This rules out the entire intermediate interval at smaller rank, not only its first width. At E=r+s the rectangular relation (x^r−1)(x^s−1) has positive mass 2, giving sharpness for 2≤n<r/g. Rank one is different: two single exponents agree exactly when their difference is a multiple of lcm(r,s).

The same two congruences can be read in the integer-lifted cellular-automaton language: residue packets sum all shifts by that period, and the rectangular relation is the exact four-site two-way switch whose signs become XOR after reduction mod 2. Integer multiplicities explain why the shorter lcm relation can still be unavailable at a specified rank. None of this recovers an integral order from its spectrum, measures the width of the Project 11 source quotient, or establishes an actual prime-gap constraint.
