# Fixed quadratic sites give every positive Gilbreath plateau height at every depth

[Euclid's fixed quadratic construction](https://github.com/eliottcassidy2000/abstract-structures/blob/fdc9b36522b6d3db89ae0eeeb5b3d0522673b248/abstract-concepts/gilbreath-quadratic-binary-site-infinite-admissible-plateaus.md) gives arbitrary height c at d≥5, but its shallow examples give only multiples 4c,2c,2c. The same fixed-drift conclusion holds for **every** d≥1 and integer height c≥1. At depths two and three the missing scale is recovered by putting the denominator into an integer-valued quadratic, rather than requiring its two summands to be integral separately. At depth four a different period-eight binary phase suffices.

Write the increasing even offsets as 2V_i, with V_0=0 and half-gaps g_i=V_(i+1)−V_i. Forward signed differences are Δ, absolute adjacent differences D.

* **d=1.** V_i=c i(i+1)/2. The half-gaps are c(i+1), so Dg=c. At odd primes either p divides c (constant image) or completing the square gives a single scaled translate of the squares, a proper subset.
* **d=2.** Choose B>2c divisible by 15 and B≡−2c mod 8. Take V_i=[B i²+c(1−(−1)^i)]/8. For even i, B i² is divisible by 8; for odd i, i²≡1 mod 8 gives the required divisibility. The first half-gap is positive and Δ²V=B/4−(c/2)(−1)^i stays positive. Thus the next absolute fold after this first fold reads |Δ³V|=c.
* **d=3.** Let S=1100 periodically and choose B>2c divisible by 15 and B≡c mod 2. Take V_i=B i+[B binom(i,2)+c(S_i−1)]/2. The period-four identity S_i−1≡binom(i,2) mod 2 guarantees integrality; g_0=B and Δ²V stays positive because |Δ²S|≤2. The next row is (c/2)|Δ³S|=(c,0,c,0) periodically; its next fold is identically c.
* **d=4.** Let S=01010000 periodically, and take V_i=B i+B binom(i,2)+c S_i with B>2c divisible by 15. Again the first fold is positive and the second gives c times |Δ³S|=(4,4,3,1,0,0,1,3). The third row is c times (0,1,2,1,0,1,2,1), and the fourth is c everywhere.
* **d≥5.** Use Euclid's duplicated or zero-inserted binomial word at the required depth.

## One wheel proof covers the three new shallow depths

At 2 the sites are even. At odd p dividing B each construction has at most two residue values, since the displayed denominators are units at p. For every other odd prime, p≥7, the quadratic drift has nonzero leading coefficient and the site image lies in a rescaled union of two translates of the squares including zero. When the translates differ by t≠0, their intersection has size (p+1+χ(t)+χ(−t))/4, at least 2 for p≥7. This follows by expanding the indicator (1+χ+1_zero)/2 and using Σ_x χ(x(x−t))=−1 (factor the corresponding difference of squares). The union therefore has at most p−1 residues. If t=0, a single translate already misses a residue. This controls the whole infinite set at once, without choosing B as a function of the requested number of sites.

## The first period-eight phase

In the unit-amplitude binary, positive-first-fold model at d=4, any successful phase satisfies Δ⁵ S=1 over F₂, so Δ⁸ S=0 and it has least period eight (a smaller least period would divide four and give Δ⁵S=0). The [exact replay](../04-computation/gilbreath-quadratic-shallow-plateau-replay.js) enumerates the 256 period-eight marked words: precisely 16 pass the integer folds, one orbit under cyclic shift and complement, represented by 01010000. It also checks 2,400 combinations of shallow depth, height and prime, using a whole period of the residue calculation at each prime. The infinite wheel proof above does not depend on that replay.

All of these are admissible candidate offsets, not infinitely many primes and not a proof of Gilbreath's leading-one claim. Finite consecutive-prime realizations remain conditional on the appropriate prime-tuples conjecture after excluding the intervening offsets.

## Sharp height-one curvature at depth two in the binary decorated model

With nonnegative first fold and a nonconstant periodic binary decoration, the condition that |Δ³ S| be a positive constant forces S to alternate. Indeed the permitted length-four words at constant 1 are 0001,0111,1000,1110; at constant 2 they are 0011,1100; at constant 3 they are 0010,0100,1011,1101; at constant 4 they are 0101,1010. Only the fourth list contains a directed cycle in the three-bit overlap graph. Thus a height-one model must use decoration amplitude 1/4. Up to translating the offsets it has
```
V_i = alpha i² + beta i + epsilon (1−(−1)^i)/8,  epsilon=±1.
```
Integrality of Δ²V says 2alpha is an integer plus 1/2, so set B=8alpha≡2 mod 4. At p=3 the two phases independently traverse all three index classes, and a nondegenerate quadratic plus its distinct translate covers the field; hence 3 divides B. At p=5 the normalized translate is 2epsilon/B when B is nonzero. The first positive eligible B=6 fails because that translate is a nonsquare modulo 5; both signs fail since −1 is a square. The next B=18 works with epsilon=−1 and beta=0: the normalized translate is a square modulo 5, both drift coefficients vanish at p=3, and larger primes cannot be covered. This gives the **sharp baseline half-gap slope 9/2** in this model at depth two and height one. The same argument does not claim sharp curvature for general nonbinary decorations.
