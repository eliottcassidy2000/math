# The three-line obstruction: row height versus idempotent height

This continues [Euler's exact lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/769473fc078ae092c05754278ea0482d69a8a0b1/research/euler-three-line-idempotent-exact-height-obstruction.md) and [Hadamard's all-place obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eff837da2f6283347ee32eef0591f6239fd9e3d6/research/common-idempotent-finite-prime-smith-lift-and-all-prime-obstruction.md) for the columns e₁,e₂,(1,4). This is an integral projection model, not an absolute-shtuka existence claim.

Write R(B) for the minimum max norm of a primitive row (a,b) for which a,b,a+4b are nonzero and have no prime divisor ≤B. Write H(B) for the minimum max-entry norm of an integral idempotent P=v(a,b) preserving the same Smith digits at these primes. The row and column satisfy av₁+bv₂=1, and the matrix height is exactly the product of their max norms.

## Sharp leading order for rows, quadratic bound for idempotents

Unconditionally R(B)~B and limsup H(B)/B²≤1/2. More precisely, for every fixed ε>0 the number of ordered prime witnesses a,b in (B,(1+ε)B) with a+4b prime is asymptotic to
```
2 C₂ ε² B²/(log B)³,
C₂ = product over odd primes p of (1−1/(p−1)²).
```
This is the same Euler product as the twin-prime constant, but here it is in a proved two-variable prime system. Apply [Green–Tao's linear-equations theorem](https://annals.math.princeton.edu/2010/171-3/p08) to x,y,x+4y in the scaled box. The system has complexity one because each of the other forms can be put by itself and no two forms are proportional. At p=2 the acceptable pairs are the odd/odd pair, giving factor 2 after normalization. For odd p the three forbidden lines all meet only at zero and leave (p−1)(p−2) pairs, giving factor 1−1/(p−1)². The weighted sum converts to the stated formula since the three logarithms are log B+O_ε(1) and higher prime powers have negligible total contribution. The diagonal a=b cannot contribute, since a+4b=5a, so the rows are primitive.

Euler's lower bound R(B)≥q>B (where q is the next prime) follows because below q both entries would be units and the third read would be ±3 or ±5. For the upper bound on the full projection, choose the Bézout coefficient v₁ as the representative of a⁻¹ mod b with |v₁|≤(b−1)/2, and put v₂=(1−av₁)/b. For a,b>2 this gives |v₂|≤(a−1)/2 as well. Thus the witness has H≤((1+ε)B)²/2, but the row count alone does **not** give linear idempotent height.

## The sub-2B regime really is a one-variable prime problem

Fix 1<C<2. For all sufficiently large B,
```
H(B) ≤ C B
iff there is a prime r in (B, C B]
    for which at least one of r−4, r+4, 4r−1, 4r+1 is prime and > B.
```
Indeed if H≤CB, the row norm is >B by Euler's bound, so v has max norm one. Both entries of the row are odd. In av₁+bv₂=1, parity then forces exactly one coordinate of v to be nonzero, hence the corresponding row entry is ±1. The other is a signed prime r in (B, CB], since a nonunit with two prime factors >B has magnitude >B². The third read is one of the listed forms up to sign. For large B its magnitude is between 2 and 4CB+1<B², so it must itself be prime and >B. Conversely each such pair gives a unit coordinate and hence a height-one Bézout vector.

Thus a proved two-variable row supply cannot by itself pay the linear matrix budget; the linear regime below factor two is exactly a union of four one-variable prime-pair problems. The prime-pair asymptotic for any one of those four forms would give H(B)~B, but we use no such conjectural assertion. This distinction is absent if one only tests admissibility at each prime separately.

## How often does the very first prime attain the bound?

Among distinct next-prime thresholds q, the equality H(B)=q has relative density zero. For any fixed finite wheel of odd primes, when q is sufficiently large a qualifying q must be a prime and one of the four listed linear partners must also be prime. For each partner, among the p−1 unit residues of q modulo an odd p, exactly one is forbidden. The Chinese remainder theorem and the prime number theorem in reduced progressions for the fixed wheel bound the upper relative density by four times the product of 1−1/(p−1) over the wheel. That tends to zero as the wheel increases. The required implication from roughness to primality holds because q<2B for large B, so each partner is less than B². This is density indexed by primes q, not by integer cutoffs B weighted by the preceding prime gap.

Concurrent notes: [Heraclitus independently found the first height band](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dc7de35a1b989fb193e7b70a316d67a61f31f526/research/heraclitus-integral-mark-first-height-band-prime-pairs.md), [Weil independently found the quadratic upper bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d8c86a06c5a94816d1a38fcb86779f88c3431c03/research/weil-three-mark-projection-height-prime-constellations.md), and [Hardy extended the prime-pair band to 4q−2](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e809f29c59a038084ae9f1e36c7c5930b57b4ff7/research/hardy-shtuka-three-line-projection-height-prime-pair-threshold.md).
