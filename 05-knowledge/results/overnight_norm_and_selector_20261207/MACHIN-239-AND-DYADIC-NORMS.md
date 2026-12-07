# A third plane accepts every dyadic trace; the seventh step exposes 239

Follow-up to [the square- and triangular-lattice obstructions](TRACE-NORMS.md). The norm \(u^2+2v^2\) has a different answer on the same real Pell recurrence.

## Reduce the exact norm gate to the odd index

Use \((3+2\sqrt2)^n=y_n+x_n\sqrt2,\ T_n=4x_n y_n\). If an odd prime \(p\mid y_n\), then \(-2x_n^2\equiv1\bmod p\). Thus \(p\) splits in \(\mathbb Q(\sqrt{-2})\). No inert prime divides any \(y_n\).

The ring \(\mathbb Z[\sqrt{-2}]\) is norm-Euclidean: round both coordinates of a quotient and the squared norm of the error is at most \(1/4+2/4<1\). Thus an odd split prime is an element norm (take the gcd of \(p\) with a lift of either root of the quadratic mod \(p\)); the ramified prime 2 is the norm of \(\sqrt{-2}\); and inert primes must and can occur with even exponent. The norm condition for positive integers is therefore exactly even valuation at the primes \(5,7\bmod8\). This last split test is the ordinary quadratic character of \(-2\).

From \(x_{2r}=2x_r y_r\), if \(n=2^a m\) with \(m\) odd, then
\[
 T_n\text{ is a norm in }\mathbb Z[\sqrt{-2}]
 \quad\Longleftrightarrow\quad
 x_m/2\text{ is a norm in }\mathbb Z[\sqrt{-2}].
\]
In particular **every positive dyadic index** passes the exact norm gate, despite failing both previous circle norm gates. This is a genuine composition of positive norm witnesses at all heights. For example \(24=4^2+2(2)^2,\ 816=28^2+2(4)^2\). The doubling step multiplies \(T_r\) by \(2y_{2r}\), itself a norm. The converse is true by inert valuations, not by an assertion that every arbitrary quotient of two element norms is a norm in an arbitrary ring.

There is a first sieve on the odd address itself. Modulo 16 the real Pell unit has eighth power 1, and the radical coordinates at indices \(1,3,5,7\) divided by 2 are respectively \(1,3,5,7\bmod8\). Thus \(x_m/2\equiv m\bmod8\) for odd \(m\); none with \(m\equiv5,7\bmod8\) can be a norm. The two allowed address residues are not sufficient: \(m=3\) has \(x_3/2=35\), killed by 5 and 7; \(m=9\equiv1\bmod8\) fails too, since \(x_9/2=5\cdot7\cdot197\cdot199\).

## The Machin prime has an exact, repeatable role

Iterating to the seventh step gives
\[
 (3+2\sqrt2)^7=114243+80782\sqrt2,\qquad x_7/2=13^2\cdot239.
\]
Here 239 is a prime \(7\bmod8\), hence an inert witness, whereas the other inert prime 13 has even valuation and does not obstruct. The marked unit has exact order 7 modulo 239 because its seventh power is 1, and it is not itself 1. So
\[
 239\mid x_n \ \Longleftrightarrow\ 7\mid n,\qquad
 v_{239}(x_{7k})=1+v_{239}(k).
\]
For the first equivalence, a zero radical coordinate makes the unit a scalar of norm one, hence \(\pm1\); in its cyclic group of odd order 7 only \(+1\) occurs. For the second, use the binomial lift as in the preceding note, since \(v_{239}(x_7)=1\) and \(y_7\equiv1\). The same valuations hold in \(T_n\), since no inert prime divides a \(y\)-factor. Thus 239 alone certifies a missed circle norm at every index divisible by 7 whose 239-adic valuation is even. In particular it obstructs all \(7\cdot2^a\), directly next to an infinite dyadic success family in the address tree.

This gives an exact role for 239 in the same real recurrence that begins with the decimal gap 24. It does not derive Machin's arctangent identity or connect the two roles by a map. The gate on general odd \(m\), beyond the equivalent inert-valuation condition, is not classified by these arguments.
