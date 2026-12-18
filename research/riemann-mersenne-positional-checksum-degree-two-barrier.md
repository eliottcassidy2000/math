# A positional checksum cannot catch both triangle and quadrangle faults at degree two

Start from the [endpoint and layer-weight registers](https://github.com/eliottcassidy2000/math/blob/5389b502d8251c92824fd4ed527d09fa8315f18a/research/littlewood-mersenne-marked-pair-syndrome-and-three-faults.md), and [Hardy's positional read](https://github.com/eliottcassidy2000/math/blob/c7decf3464ce5ffd8872e460e19bc514b30d1676/research/hardy-mersenne-four-fault-positional-check-exact-modulus.md). For odd m≥3 and N=2^m−1, take a prime q | N. Give each layer i any polynomial f_i(x) of degree ≤2 over F_q, where x is the positive start of a named edge. Then **no single added checksum Σ_e f_i(x)·report(e) detects all errors on up to four distinct sites with signs ±1**. The obstruction holds even with independent coefficients in every layer.

## Commuting quadrangles force the quadratic coefficients to zero

Write f_i(x)=a_i x²+b_i x+c_i. Use a commuting parallelogram with different steps A=2^i and B=2^j. Its four vertices 0,A,B,A+B are distinct modulo N: for odd m≥3 their positive powers are distinct and A+B<N. The old registers miss any signing with opposite faults at the two edges of each layer, independent of the two overall signs. Translating its base start x over the clock, the new checksum has the form
```
±(f_i(x+B)−f_i(x)) ±(f_j(x+A)−f_j(x)).
```
Its slope in x is 2(±B a_i ±A a_j). Since every x residue mod q occurs, a nonconstant affine checksum vanishes somewhere. To avoid all such faults, the slopes for both sign choices must vanish. As 2,A,B are units, this forces a_i=a_j=0. Thus every permitted checksum must in fact be affine in the start.

## The triangle forces the remaining slopes away

A translated progression with three equal signs is also invisible to the old registers. Its added value up to sign is f_i(x)+f_i(x+A)+f_(i+1)(x), with subscripts cyclic. The same root argument now forces 2b_i+b_(i+1)=0 for every i. Iterating around the clock gives b_i=(−2)^m b_i=−b_i in F_q, hence b_i=0. But with only constants the commuting quadrangle again vanishes. This proves the impossibility.

## A cheaper separate repair

There is no need for a second positional moment if the fault weights are ±1. Keep Hardy's linear start sum mod any divisor q₀|N with ord_(q₀)(2)=m, and append just the **parity of the total signed report**. The parity detects every odd number of ±1 faults, in particular the three-fault progressions; the endpoint register detects one or two distinct sites, and the positional sum detects four. The two added registers can be encoded as one residue mod 2q₀ by CRT. If a single *native* odd modulus is required and N has a divisor q₁>1 coprime to q₀, combine the linear start sum mod q₀ and the constant total sum mod q₁; 3 is a unit modulo q₁ for odd m. At 511 this gives one residue modulo 511 using positional weight mod 73 and constant weight mod 7.

The impossibility is for one per-layer degree-two polynomial checksum over a prime divisor, not arbitrary nonlinear coding or every alphabet. Compare the [marked versus aggregate syndrome](https://github.com/eliottcassidy2000/math/blob/4032f50eef35699109b074a735854db7a18cdbae/research/mersenne-marked-pair-syndrome-four-fault-classification.md) and the [type-fault distinction for the rainbow packing observer](https://github.com/eliottcassidy2000/math/blob/091db03d6ab4506474efb6158b94f763b597c154/research/riemann-mersenne-three-step-block-read-types.md). This is a read fault statement, not a positivity or global gluing result.
