# Exactly which extension counts forget an elliptic base trace

[Hadamard's cubic descent collision](https://github.com/eliottcassidy2000/math/blob/e21094b2eabb6449fbe0e4cd377e5cfce8845911/research/hadamard-elliptic-cubic-extension-marked-descent-collision.md) and [Euler's cubic-plus-quintic separation](https://github.com/eliottcassidy2000/math/blob/848f9b03cb18bc2f5fe2e5df7e90423b06db6c58/research/euler-elliptic-cubic-quintic-traces-all-curves.md) suggest asking for a complete list for every extension degree. For actual Hasse-range traces there is one: **one signed quintic read already suffices**, as does any single extension degree coprime to six.

Let p>3 be prime. For an integer a in the Hasse interval, let A_n(a) be the sum of nth powers of the roots of X²−aX+p. Distinct Hasse-range integers a,b have A_n(a)=A_n(b) if and only if one of the following holds:
```
minimal degree       condition on the base traces      when equality recurs
2                    a=−b                             2 | n
3                    a²+ab+b²=3p                      3 | n
4                    a²+b²=4p                         4 | n
6                    a²−ab+b²=3p                      6 | n
```
The four conditions are pairwise disjoint for distinct a,b. Consequently a set of signed extension reads has exactly the collision relation of its degrees' gcd. Degree five alone is injective on the Hasse range, and cubic plus quartic reads also suffice. This improves the number of reads on that range; Euler's integer result outside the Hasse interval is a different statement.

## Proof

The two roots for each trace are complex conjugates of modulus √p. Equal nth traces and equal nth determinant p^n imply equal unordered pairs of nth powers. Choose roots α,β with α^n=β^n. Their ratio ζ is an nth root of unity in the compositum of the two imaginary quadratic fields. That compositum has degree at most four and Galois group of exponent two. Consequently the possible root-of-unity orders are 1,2,3,4,6,8,12: the two additional degree-four candidates 5 and 10 would give a cyclic quartic field, which cannot be a subfield here.

Put c=ζ+ζ^(−1). Write α=ζβ and compare the real parts a/2,b/2 at common modulus √p. Eliminating the imaginary coordinate gives
```
a²+b²−c ab = p(4−c²).
```
For order 8 or 12, c=±√2 or ±√3. Rational and irrational parts force ab=0, leaving a²+b²=2p or p, impossible since p>3. Order 1 gives a=b and order 2 gives a=−b. The remaining values of c for orders 3,4,6 are −1,0,+1 and give the listed forms. Conversely if one of those three forms holds, choose ζ with the stated real part. For a root β of trace b, choosing its imaginary sign gives real part a/2 for ζβ by that same squared identity. Since |ζβ|=√p, it is a root of trace a. Thus equality holds for every multiple of the indicated order.

The twist condition is incompatible with the other three (it would force one square to be p, 2p or 3p). The cubic and sextic conditions together force ab=0 and a²+b²=3p. The quartic with either of those two forces |ab|=p and a²+b²=4p, hence { |a|, |b| }={1,p}, which cannot have that squared sum. The recurrence replay over primes 5 through 97, Hasse trace pairs and n=1,…,24 checked 195,288 instances.

For the local tournament link, a signed trace from the two-anchor score over F_(p^n) is A_n(a_p); hence a degree-five board recovers the *base Euler factor* without its base board. It cannot recover a named Frobenius descent action on a split model, nor does the classification give a global BSD rank implication.
