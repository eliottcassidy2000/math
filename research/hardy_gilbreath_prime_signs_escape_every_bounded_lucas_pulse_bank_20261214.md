# Actual prime signs escape every bounded Lucas-pulse bank

This is an asymptotic counterpart to the finite [sheared toll certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/24eaf880352b161b90d1cd4ff60cbe0bd4aea32b/cards/marked-ray-escape/gilbreath-sheared-pascal-support-certificate.md), the [exact narrow phase metric](https://github.com/eliottcassidy2000/abstract-structures/blob/1319b87381e509ed6048f832e6f5c2d87667db3c/cards/marked-ray-escape/gilbreath-phase-word-pulse-metric.md), and the [four-pulse motif check](https://github.com/eliottcassidy2000/math/blob/0dae8a885f39e3f18feb67259a9b49b000c8cd03/research/hardy_gilbreath_four_lucas_pulses_and_fixed_collar_toll_20261214.md). It is only qualitative, but allows completely unrelated translations and submasks in all members of the bank.

**Theorem.** For every fixed K, all sufficiently long prefixes of actual consecutive odd-prime mod-four signs require more than K terms of the form
```
i ↦ 1[ J is a binary submask of A−i ]
```
in an XOR representation. Separate nonnegative J and A may be chosen for each term and for every prefix; require A−i≥0 on the represented prefix. The actual prefix can optionally be complemented by one overall bit without changing the conclusion. Consequently, in the terminal synthesis lemma with i<n−r and budget K=H+r+1, the required total budget tends to infinity whenever n−r→∞. This forces H→∞ for every fixed r, but gives no rate and does not subtract a growing r from K.

## Compactness isolates the only two ways a pulse can persist

Suppose prefixes of increasing lengths have representations with ≤K pulses. Pad with zero pulses (choose a mask larger than its finite argument range), pass to a subsequence on which all offsets and masks converge bitwise in Z₂, and also on which the individual pulse outputs at every fixed i stabilize. This uses only diagonal subsequences of finitely many binary coordinates at each index, not a continuity claim for the whole submask operation. Write A∞ and J∞ for one pair of limits and f(i) for its pointwise limit.

* If J∞ has infinitely many marked bits, the support of f has natural upper density zero. For every b, f(i)=1 imposes the submask constraint on the first b bits of A∞−i, a condition on exactly 2^(b−s_b) residues out of 2^b, where s_b is the number of marks there. Since s_b→∞, upper density is zero.
* If J∞ has finitely many marked bits, their test is a periodic function g(i) of a fixed dyadic period. For fixed i,j with g(i)=g(j)=1, choose a bit cut b above all those marked bits. The low part of the original masks eventually has exactly the specified marks; the remaining gate sees only the high part of A−i and A−j. If A∞ is not a nonnegative ordinary integer, the unsigned truncations A∞ mod 2^b go monotonically to infinity. Choose b so both i and j are below this truncation. Then for all late elements of the subsequence neither subtraction borrows at that cut, so both high parts are equal and f(i)=f(j). For nonnegative integral A∞=a, choose 2^b larger than a,i,j. On the tail i,j>a both subtractions borrow exactly once, hence their high parts are again equal. Thus f eventually equals g or zero. This also includes the empty low mask; high gates drifting away do not create an additional arbitrary tape.

Taking an XOR of finitely many such limits, the prime signs must agree with a single eventually periodic tape except on a set of upper density zero. A fixed complement just changes the periodic tape.

## Actual prime signs do not have that property

Let T be the putative period past its initial finite segment. By [Maynard, *Dense clusters of primes in subsets*, Theorem 3.3](https://arxiv.org/pdf/1405.2593), for each of the two reduced classes mod 4 a positive proportion of starting prime ranks begin a monochromatic run of T consecutive primes in that class. Take the class opposite to any fixed phase of the periodic tape. Every such run sufficiently far out contains an error, since its T sites cover all the phases. Each error can be charged by at most T run starts, so the error set has positive lower density. This contradicts the conclusion above.

This argument separates spatial **fixed-column efficiency** from the global bounded-bank model: different translations and arbitrary high submask bits were allowed, and even then no bounded bank describes longer and longer prime prefixes. It does not control how fast the pulse count increases, the growing 6→2 collar, or Cramér-scale prime gaps.

**Other residue colorings.** The compactness lemma itself is independent of the primes. For the last step one can replace mod four by any fixed modulus q whose reduced residue classes are split into two nonempty color sets. Choose one reduced class of each color in Maynard's theorem. The same positive-density monochromatic strings then rule out every bounded bank for this new prime-color tape. This does not say that the unsigned prime-gap triangle reduces to a linear rule at odd q.
