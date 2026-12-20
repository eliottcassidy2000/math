# The maximal positive-gap height has an exact one-defect cutoff

Take a positive integer half-gap cap H divisible by 3. In the [top-height Lucas filter](https://github.com/eliottcassidy2000/math/blob/670a0b949f3349381c434e275497e04e27be96fa/research/littlewood-gilbreath-top-height-lucas-wheel-transfer.md), reaching H-1 at positive depth forces the word to use only 1 and H. **There can be at most one 1 in an admissible word, not merely no two consecutive 1s.** The H jumps are stationary modulo 3, and two unit jumps would together see all three residues, however far apart. With no unit jump the cone is zero. Thus every surviving top-height word is
```
H repeated a times, then 1, then H repeated b times.
```
Its depth is n=a+b, and its apex is H-1 exactly when a AND b is zero (bitwise). Indeed, away from depth zero the all-H indicator contributes zero to the Lucas XOR; the sole defect contributes binomial(a+b,a) mod 2. This completely removes the need for long-word enumeration at this height.

## Two integers describe every wheel obstruction

Let p be the least odd prime not dividing H, and put A=p-2. For each odd prime q not dividing H, let t_q be the inverse of H modulo q in {1,...,q-1}, and define
```
b_q = q-3               if t_q=1,
      2q-2-t_q          otherwise.
B   = min b_q over odd primes q not dividing H.
```
Then the template is all-prime-admissible **if and only if** a,b<=A and a+b<=B. One may start B at 2A and stop testing once q-3>B. This is a finite formula, with no distributional assumption on actual primes.

Proof: modulo q dividing H, the word visits just two offset classes. For q not dividing H, normalize by H so the long jumps become +1 and the middle jump +t_q. After allowing a shift to avoid zero, let x in {1,...,q-1} be the position immediately before the middle jump and y its nonzero target. The two straight runs fit exactly when a<=x-1 and b<=q-1-y. For t_q=1 there is no nonzero wrap, so this reduces to a+b<=q-3. For t_q>=2, a wrap has x between q-t_q+1 and q-1 and y=x+t_q-q. Existence of such an x is equivalent to
```
a <= q-2,   b <= q-2,   a+b <= 2q-2-t_q.
```
Any no-wrap configuration also satisfies these three inequalities, so this is the full condition. Intersect over q and keep the tightest coordinate bound. Full gaps are even, so modulo 2 there is no obstruction. All-prime-admissibility is a statement about offsets; it does not assert their consecutive-prime occurrence. For actual prime starts larger than the tested primes the same exclusions apply unconditionally; small starts require a separate check when making a globally quantified finite-prime statement.

## Exact cutoff and how to attain it in the relaxation

The last possible depth is
```
min(B, 2^(1+floor(log2 A))-1).
```
The binary bound follows because disjoint bit sets from a,b<=A can only use the bits up to the highest bit of A. Conversely any n at most that binary bound is a disjoint sum of two numbers at most A: split its highest bit from the rest (or take one summand zero when n<=A). For n<=B the chosen pair also passes every prime. With standard finite CRT guards and a prime-tuples hypothesis, it would then occur as a block of consecutive primes. No such hypothesis is used for the upper obstruction.

Examples (H,p,B,last depth) are (6,5,2,2), (30,7,8,7), (105,11,10,10), (210,11,8,8), and (315,11,12,12). For H=210 the first missing prime is 11, but B=8 is instead forced by 11 itself via inverse 1 (because 210 is 1 modulo 11). The minimum is taken over all relevant primes, not assumed to occur at the first missed prime. An independent enumeration of 11,320 pairs for caps divisible by 3 through 600 agreed with both the exact admissibility test and the exact Lucas maximum.

This is a classification of the highest positive-depth half-gap value in capped cones, not a claim about lower heights or the leading wall from prime 2.
