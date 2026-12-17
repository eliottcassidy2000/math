# The two tight-shore cap constants are sharp for factor-pair visibility

The [tight-shore multiplicity test](https://github.com/eliottcassidy2000/math/blob/98c30c02c5048df1d8faf0838dc835a95c388477/research/twin-chowla-tight-shore-pool-two-use-visibility.md) gets at most one unordered unitary factor pair below cap slack asymptotic to 2 q^(1/4) when q≡1 mod 4, or √8 q^(1/4) when q≡3 mod 4. Both constants are best possible for that **factor-pair counting step**, even along squarefree moduli of natural arithmetic families. The examples below give exactly two pairs, not just an upper-bound obstruction with abstract real factors. They do **not** claim that a single live prime hits all four resulting root orientations.

## Construction at the lattice spacing

Use four pairwise coprime odd factors a,a+u,b,b+v and put q=a(a+u)b(b+v), R=(a+u)(b+v). The two unitary factorizations are
```
(a(b+v), (a+u)b)       and       (ab, (a+u)(b+v)).
```
Their sums differ by exactly uv. In both constructions b=(v/u)a+O(1), so the shores of the first pair differ by |av−bu|=O(1). The sum of the first pair is consequently 2√q+O(1/√q). The sum of the second pair is R+q/R. This gives
```
(R−√q)²/R = R+q/R−2√q = uv + O(1/√q),
(R−√q)/q^(1/4) → sqrt(uv).
```
For each fixed modulus the two named pairs really lie under cap R. Conversely this interval has room for at most two lattice points of its class for large a, since its width tends to the lattice spacing uv, not twice that spacing. No factor pair can occur between the two exhibited sums.

* For q≡1 mod 4 use u=v=2 and b=a+6 with odd a≡2 mod 3. Every pairwise common divisor must divide a difference in {2,4,6,8}, and none of the four factors is divisible by 2 or 3. Their common product is 1 mod 4. The sums are exactly four apart. Example: 11,13,17,19 give q=46,189, cap 247, sums 430 and 434.
* For q≡3 mod 4 use u=2,v=4 and b=2a+1, with odd a≡2 mod 3 and a≡1 mod 5. The cross gcds divide, respectively, 1,5,3,1; the same-side gcds divide 2 and 4. The congruences therefore make all gcds one. The first pair of raw factors has product 3 mod 4, and the second has product 1 mod 4. The sums are exactly eight apart. Example: 41,43,83,87 give q=12,730,623, cap 3,741, sums 7,136 and 7,144.

Each family has a positive proportion of allowed a with all four factors squarefree. On the specified arithmetic progression the four forms are primitive at every prime not dividing its step, and at most four classes per p² are forbidden there. At primes dividing the step there is no fixed square obstruction: all forms are odd, the first family has no 3-divisible form, and for the second family one can impose the displayed a=41 modulo 9 and 25 to verify squarefree admissibility at 3 and 5. For p beyond a fixed cutoff, the excluded sets through parameter A have size O(A∑1/p² + √A), summing the elementary count for each form over p≤O(√A). A fixed small-prime CRT product converges to a positive limit and the tail tends to zero. Because the four factors are pairwise coprime, their product is squarefree.

The squarefree refinement means the (q^{1/4}) cap constants cannot be enlarged by transferring unitary-divisor counting to a primitive factor bank. It does not control which carrier-prime signs occur on those orientations, or deterministic cancellation. The topology of the count is a two-way swap between the same four coprime blocks, rather than new information caused by a square factor.
