# Three fixed Gilbreath marks: exact sparse counterexamples at every nonsingleton scale

**Proved.** Fix the two endpoint half-gaps and the central mark (D^s a)_s as in the [atomic length-3s strip](https://github.com/eliottcassidy2000/math/commit/6d4be7a6a344a1abd15d3deb73e750c0b3dd2386). For every integer scale s≥2 the final height (D^(3s)a)_0 is unbounded from these marks even requiring admissibility at every prime. If the two fixed endpoints are A and the middle mark is zero, the least number of half-gaps different from A needed for a nonzero final height is exactly

- **1** if s is not a power of two;
- **2** if s is a power of two with s≥4;
- **3** if s=2.

At dyadic scales the smallest alphabet has three values, including A; at nondyadic scales two values suffice. At s=1 the zero middle mark and equal endpoints force an exactly zero final height. The new nondyadic failure and sharp sparsity do not require block dilation.

## Nondyadic: a single address outside the middle cone

Subtract the constant baseline so both endpoints are zero, and put one positive pulse at u=2^v₂(s), the lowest set bit of s. For nondyadic s, u<s, so the middle cone on positions s,…,2s sees no pulse. A two-valued row evolves by XOR after rescaling; the final bit is the parity of binom(3s,u). The lowest set bit of 3s is also u, so this binomial is odd by Lucas's rule (or by the factorization of (1+X)^(3s) over F₂). The final height is exactly the pulse amplitude. This is the isolated single-pulse mechanism in the [dyadic dilation result](https://github.com/eliottcassidy2000/math/commit/6005a7c5f7554593817ed5b000a420287e3343b8), but here the address is deliberately *not* a dyadic block boundary.

## Dyadic s≥4: two amplitudes at the first two interior sites

In a zero row put 1 at position 1 and 3 at position 2. The middle cone again sees neither pulse. With zero padding to the right, the first three entries evolve, after the initial state (0,1,3), as
    (1,2,3) → (1,1,3) → (0,2,3) → (2,1,3) → (1,2,3).
The first entry at time 3s is therefore 2, since 4|s. A finite row of length 3s+1 gives the same apex because only that dependency window is used.

No dyadic counterexample can use a two-value alphabet: over F₂, (1+X)^(3s)=(1+X^s)^3 has support {0,s,2s,3s}, and (1+X)^s has support {0,s}. Thus the equal endpoints and a zero middle mark force a zero final bit, hence an exact zero for a two-valued row. In particular one pulse cannot suffice. This obstruction does not apply to the two-amplitude witness because the integer updates do not preserve its two nonzero labels as a single XOR bit.

## Scale two: why a third pulse is necessary

The middle test requires |a_3−a_2|=|a_4−a_3|. Subtract A, with endpoints zero; the remaining entries may have either sign. For an upper bound take (0,1,3,0,3,0,0), whose middle mark is zero and apex is 2.

For the lower bound with at most two nonzero positions, the following list is exhaustive up to reversing the strip.
- If the two positions are (1,5), D² of the shifted row is (0,|x|,0,|y|,0) for their amplitudes x,y. Its apex after four more differences is zero.
- If they are (1,3), D² is (0,u,0,|y|,0), u=||x|−|y||, again with zero apex.
- If both amplitudes are in the middle cone, they must be at (2,4) with equal **absolute** amplitudes, or at (2,3) with amplitudes 2x and x. For (2,4) the first difference row is independent of their signs and is the same as the two-valued case, with zero apex. For (2,3), D³ is a constant row of |x|, giving zero apex. One nonzero position was already ruled out by the dyadic binary test.
At scale one, equal endpoints and equal middle entries visibly produce zero after three differences.

## Exact all-wheel lift

For any of the nonnegative witnesses v above choose A to be the product of primes at most 3s+2 and a=A+T v, with T a positive multiple of A. The observed endpoints are A, the middle mark is zero, and homogeneity away from the first row gives apex T times the stated output. Every associated prime offset is divisible by every prime at most 3s+2, and larger primes cannot be covered by only 3s+2 points. Thus the same fixed marks, at each s, allow unbounded heights even through the full admissibility test. Actual consecutive-prime realizations are conditional on Dickson, as in the original dyadic construction. This is an obstruction for a local certificate, not a disproof of the leading-one conjecture.
