# A203069: the two composite collars are not independent

Build on the [exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) and [Hardy's third pair](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce). Let H={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}. Except for the prefix center, a double miss is an H-prime center with both p−36 and p−34 composite. This note separates an exact local law from its conditional transfer to prime centers.

## Exact finite wheel

At each prime q let R_q be the residues r for which every r+h is nonzero mod q, m_q=|R_q|, a_q=1 if 36 mod q is in R_q, and b_q=1 if 34 mod q is in R_q. Pick uniformly among surviving classes on a squarefree wheel. The Chinese remainder theorem makes these local choices independent. The two possible collar hits at a given odd prime are mutually exclusive. At q=2 both are forbidden already.

At 11 the local survivors are {1,3,9}; residue 3 forces the −36 collar and residue 1 the −34 collar. At 13 the survivors are {8,9,12}; only residue 8 forces a collar, the −34 one. At 2,3,5,7 there is no available collar hit. Thus on the nine surviving classes mod 30030, the counts for neither, −36 only, −34 only, both are (2,2,4,1). In particular 47 mod 30030 is the unique both-certified class on this wheel, and 13 is the least prime cutoff that can certify both via distinct small divisors. Hardy's third center falls in the −34-only cell: its residue 27347 is 1 mod 11 and 8 mod 13, so both 11 and 13 hit the *same* collar. A count of small divisors alone would not distinguish it from two successful hits.

More generally let S_i(y) be the probability collar i has no divisor ≤y, and S_{12}(y,z) the joint survivor probability. Then
```
S_1(y) = product_{q ≤ y} (1−a_q/m_q)
S_2(z) = product_{q ≤ z} (1−b_q/m_q)
S_12(y,z)/(S_1(y)S_2(z))
  = product_{q ≤ min(y,z), a_q=b_q=1} (1−1/(m_q−1)^2).
```
Indeed at a shared eligible prime the joint survivor probability is 1−2/m_q rather than (1−1/m_q)^2. Distinct eligible primes are independent. Thus absence of a small divisor at the two collars is negatively correlated, and so is presence. At cutoff 13 the ratio is exactly 3/4: 2/9 joint, against (2/3)(4/9)=8/27 independently. For any shared cutoff ≥11 the ratio is strictly below 1. As both cutoffs tend to infinity it converges to a positive constant (partial product through 100000 is 0.7229849303, not a certified decimal for the infinite product). For q>48 all 13 offsets are distinct mod q, m_q=q−11 and the factors differ from 1 by O(q^−2).

Let C_i=e^(−γ) product_q [(1−a_q/m_q)/(1−1/q)] with b in place of a for collar 2. The products converge absolutely, since beyond 48 the ratios are 1+O(q^−2). Mertens' product theorem gives S_i(y) ~ C_i/log y and S_{12}(y,y) ~ κ C_1 C_2/(log y)^2, with κ the positive correlation ratio above. This concerns uniform wheel survivors and does not depend on prime randomness.

## Transfer to prime centers: fixed cutoffs first

Assume the Hardy–Littlewood prime-tuple asymptotic for H in each fixed admissible progression on the chosen wheel. For a fixed wheel, every surviving residue has the same leading constant: at primes dividing the modulus the linear forms are fixed nonzero, while away from the modulus the invertible slope preserves the forbidden-residue count. Hence every finite wheel distribution above is also the limiting distribution over H-prime centers. It is unchanged if sampling only actual double misses. In fact, by the [Green–Tao prime-tuple upper bound](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf#page=5), only O(X/log^12 X) centers up to X have either collar prime, unconditionally. The same sieve gives D(X)=O(X/log^11 X) for double misses. Thus under the H asymptotic the collar condition changes only a vanishing fraction, and the full 47 mod 30030 certificate accounts for asymptotically 1/9 of all double misses.

Taking y→∞ here is **after** X→∞ for each fixed y. No uniformity in a growing wheel, unconditional infinitude, or prediction of the fourth pair is asserted.
