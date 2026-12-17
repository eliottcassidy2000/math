# The sharp cubic family's gate densities fill an interval in the limit

[The squarefree cubic subfamily](https://github.com/eliottcassidy2000/math/blob/90bfff2c428b1316ce375cf0c68c81504cebf100/research/hardy-twin-chowla-squarefree-sharp-lag-with-primitive-gates.md) has h=2k(k+2), q=(h/2)(h−1)(h+1) squarefree, k≥3 odd. [Parmenides' exact local density](https://github.com/eliottcassidy2000/abstract-structures/blob/df0cecc6d9259d5281f44b34a8a5d9df40a9a3d1/concepts/exact-vs-noisy-traces/twin-cubic-cross-root-lag-squarefree-gates.md) gives the fraction of starts in its paired progression passing all four gates:
    
    F(q) = ∏_(p≥3) (1−4/p²) · ∏_(p|q) (p²−2)/(p²−4).

The set of subsequential limits as k→∞ through the squarefree family is **the full closed interval** with endpoints

    (1−2/9) ∏_(p≥5)(1−4/p²)    and    ∏_(p≥3)(1−2/p²).

They are about 0.5300 and 0.6453. This describes the densities of nonzero reads, not the signs of surviving terms.

## Prescribing the small prime pattern

The prime 3 divides every q because it divides h(h−1)(h+1). For every p≥5 we can prescribe presence or absence independently at finitely many primes, without introducing a square. For presence choose k≡p mod p²: k then has p-valuation one and the other three factors are p-units. For absence there is at least one allowed class modulo p. If p≥7, the four polynomials have at most six roots in total; at p=5 the residue k=4 is allowed. Choose an odd residue, and choose a permissible class mod 9 for 3. The finite CRT assignment leaves positive density of squarefree parameters in that progression, by the same squarefree sieve as in the linked proof. The large-prime tail estimate there also applies after a finite progression restriction (bound the count by the unrestricted tail, then send its prime threshold to infinity). Therefore unbounded k realize every finite divisibility specification, exactly, and the rest contributes a uniformly vanishing logarithmic error as the specification grows.

## Why there is no hole in the interval

Let a_p=log((p²−2)/(p²−4)) for p≥5. The previous step identifies the logarithmic limit set, after the forced p=3 baseline, with all subseries sums of these positive summable a_p. For every prime p≥5,
    
    a_p ≤ Σ_(prime r>p) a_r.

For p≥23 this follows because there are at least five primes in (p,2p], by the classical fifth Ramanujan prime R₅=41 ([Sondow, Nicholson and Noe](https://arxiv.org/abs/1105.2249)). Each contributes at least 2/(r²−2)>1/(2p²), while a_p≤2/(p²−4)<5/(2p²). For p=5,7,11,13,17,19, multiplying the rational factors for the following primes up to 29,23,17,19,23,29, respectively, already exceeds the factor at p. Those are exact finite inequalities, not numerical assumptions about the tail.

In a decreasing summable positive sequence with each term at most its following tail, the two possible choices at each step cover the entire interval of remaining sums. Recursively pick either branch containing the target remainder; the remaining tail tends to zero. Thus the subseries sums form the whole interval from zero to their total. Exponentiating and restoring the forced baseline gives the endpoints displayed above. Both are approached by unbounded squarefree moduli; neither corresponds to a finite modulus in the nontrivial family.
