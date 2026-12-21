# A sibling sieve lowers the logarithmic Collatz growth correction

The near-critical parity test from the [clock-error discussion](https://github.com/eliottcassidy2000/math/blob/721f77b597adcfbcc5e2adbaf2f7e91513a836/research/collatz-clock-readout-adversarial-prefix-errors.md) uses the exact product on a shortcut orbit. Treating all distinct odd states as possible gives a growth correction (log T)/6. Removing odd multiples of three alone changes that coefficient to 1/9. Using the inverse-fiber mark from [Principia's public frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) sharpens it further, to **3/32**.

In the odd accelerated map U(x)=(3x+1)/2^v₂(3x+1), a nonrepeating orbit uses at most one odd preimage of each odd endpoint. All odd preimages of the same endpoint are a chain x↦4x+1: exact valuation exponents for an endpoint coprime to three have a fixed parity, and adding two maps x to 4x+1. Apart from a possible initial odd state, every odd state on a positive shortcut orbit is coprime to 3. To bound a reciprocal sum, replace each visited odd preimage by the least *coprime-to-three* member of its fiber. Distinct endpoints give distinct replacements, and moving each down only increases its reciprocal.

The possible replacement values are exactly the odd integers coprime to 3, except for the following two disjoint progressions:
```
n ≡ 5 (mod 24),     n ≡ 85 (mod 96).
```
Indeed the backward step (n−1)/4 is available exactly when n≡5 mod 8. If this predecessor is coprime to 3, n cannot be least. With n itself coprime to 3, the predecessor in this case is 1 mod 3, giving n≡5 mod 24. If the predecessor is divisible by 3, a second backward step is the only remaining possibility: if it exists the second predecessor is 2 mod 3. Writing n=16u+5, the condition that u be odd and 2 mod 3 gives n≡85 mod 96. If neither smaller coprime value exists, the chain cannot reach another one, since a missing backwards step ends that chain. This gives 27 allowed residues modulo 96, density 9/32. No claim is made that an actual orbit can saturate this finite sieve.

If a non-eventually-periodic orbit has m odd sites in its first T shortcut steps, their successors in the odd accelerated map are distinct. A possible initial multiple of 3 contributes just a bounded extra term. The sum of reciprocal values of the m smallest members of the residue set is (9/32)log(m+1)+O(1): split by residue class or compare with the asymptotic r_i=(32/9)i+O(1). Hence
```
log(x_T/x_0)
  = m log 3 − T log 2 + Σ_(odd sites x) log(1+1/(3x))
 ≤ m log 3 − T log 2 + (3/32)log(T+1)+O(1).
```
Here the sum bound uses log(1+u)≤u. In particular, arbitrarily long prefixes with
```
m ≤ T log_3(2) − [3/(32 log 3)] log(T+1) − ω(1)
```
force eventual periodicity. If a finite check assumes only that the observed prefix has not repeated, omit its final odd step when its next odd endpoint lies outside the prefix, paying at most an O(1) amount. Neither the sieve nor the periodicity implication rules out nontrivial cycles. The difference from an unordered state histogram is the named successor: two different small ancestors of the same endpoint cannot both contribute.
