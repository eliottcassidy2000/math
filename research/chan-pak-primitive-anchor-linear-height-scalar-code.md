# A fixed matrix alphabet gives power-law many prime-avoiding Chan–Pak counts

Combine [the primitive anchor matrices](https://github.com/eliottcassidy2000/math/blob/c4a70ce80ecde1e508bafcdbfda15406fee4197b/research/shannon-chan-pak-primitive-anchor-binary-address-finite-prime-avoidance.md) with [the terminal marked read](https://github.com/eliottcassidy2000/math/blob/ca5d1530acf637136569b0cc632c751b11edbc4a/research/chan-pak-terminal-root-returns-two-register-product.md). Avoid increasing the physical gap length to encode each successive bit. Instead read the exact projective state backward, then encode its two integral coordinates into one count only at the end.

Fix a finite list of primes to avoid, including 2 and 3. Choose positive even R divisible by ord_p(2) for all listed p≥5. For each bit use a last matrix M_2 or M_(2+R), both preceded by L−1 fixed copies of M_2, where L is a common multiple of the orders of M_2 in GL_2(F_p) for those primes. Write
```
M_t = [[193,230],[230·2^t,274·2^t]].
```
Each whole bit block acts as the identity at the listed primes ≥5. Start with the positive gap t0 odd and t0+1 divisible by R, so (A,P)=(1,2^t0). The inherited mod-2 and mod-3 arguments preserve odd A, even P and the nonzero line (1,2) modulo 3 at every step; L need not be odd.

**Address as a state.** For positive A,P the output slope P'/A' lies in
```
2^t [230/193, 274/230].
```
Both endpoints follow by writing the quotient as a convex average with weights 193A and 230P. The two intervals for t=2 and t=2+R are disjoint. Thus the last bit is uniquely recovered from its slope, with exact rational comparisons. Invert its nonsingular last matrix and then M_2^(L−1) to recover the previous state; repeat. This gives 2^J distinct states after J bit blocks, with all matrix sizes and exponents fixed independently of J.

**Address as an actual Hamilton count.** The state starts and stays in the positive-gap sector, so a terminal transitive module of length r reads H=A+2^r P. Choose a uniform integer r=r(J)≡1 mod R with 2^r larger than the maximum possible A. A fixed bound of the form K^J times the seed norm follows from multiplying the maximum infinity norms of the two block matrices. Thus r=O(J), not O(J²). Now H mod 2^r recovers A exactly, euclidean quotient recovers P, and the backward slope decoder recovers the word. The attached tournament stays strong (after a strong anchor prefix, the old last anchor reaches the newly appended vertices through the old prefix).

At the listed p≥5 the terminal count is H≡1+2·2^t0≡2; at 3, r odd gives H≡A+2P≠0 on the preserved line, and H is odd. There are consequently 2^J distinct prime-list-avoiding Hamilton counts below exp(CJ) with C depending only on the list, hence at least cX^δ below X for a fixed δ>0. The graph witness size is also O(log X) along these layers. This sharpens the previous exp(O(J²)) height guarantee without claiming density one, a prime theorem, or a selector for arbitrary exact targets.
