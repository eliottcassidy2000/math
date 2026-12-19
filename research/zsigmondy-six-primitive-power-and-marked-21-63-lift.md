# Bang–Zsigmondy at six: new local precision, unchanged pooled period

There is an exact arithmetic counterpart to the distinction between
the projected event and its retained provenance in the
[18,540,463 wheel extension](https://github.com/eliottcassidy2000/math/blob/36835355cbeac283df130a0c97c3053781d62640/research/gilbreath-six-hole-jump-marked-s6-retention-obstruction.md).
It uses the previously marked integers 7, 21 and 63, and does not
identify a prime-gap operation with a group automorphism.

## Three different observations at exponent six

For the sequence 2^n−1, a primitive prime divisor is a prime
appearing at no smaller positive exponent. The classical
[Bang–Zsigmondy theorem](https://nonagon.org/ExLibris/sites/default/files/pdf/Integral-Divisors-Birkhoff-Vandiver-1904.pdf)
says one appears at every n≥2 except n=6. At that rung,

```
2^6−1=63=3²·7,    Φ₆(2)=3.
```

The support ledger sees no new prime: 3 occurs first at exponent 2,
and 7 first at 3. The prime-power ledger sees something genuinely
new: 9 occurs first at exponent six. Indeed ord_3(2)=2 and
ord_9(2)=6. Thus the 3-local orbit grows by a factor of three.
The reduction of its cyclic clock to the old one has kernel
{1,4,7} mod 9.

Nevertheless the pooled, marked doubling clock does *not* grow:
```
ord_7(2)=3,   ord_21(2)=lcm(3,2)=6,
ord_63(2)=lcm(3,6)=6.
```
Projection mod 21 therefore bijects the cyclic subgroup generated
by 2 mod 63 onto the corresponding cyclic subgroup mod 21.
This is not a bijection on the entire unit groups. The old
7-coordinate already provided the extra factor three that the
3-coordinate gains on lifting. The extra ternary digit is real,
but it does not buy an extra pooled phase.

## This is the only silent lift on the exact 7·3^j ladder

For j≥1, ord_(3^j)(2)=2·3^(j−1). For a direct check, write a
putative exponent as 2u because odd exponents do not give
1 mod 3. Then v₃(4^u−1)=1+v₃(u) by binomial lifting:
raising 1+3^k c with 3∤c to the third power adds exactly one
unit of valuation, and raising to a power prime to 3 changes
none. CRT now gives, with j=0 interpreted as modulus 7,

```
ord_(7·3^j)(2)=3                 (j=0),
ord_(7·3^j)(2)=6                 (j=1,2),
ord_(7·3^j)(2)=2·3^(j−1)         (j≥3).
```

Hence the lift 21→63 is exactly the unique unchanged period on
this ladder; the next lift to 189 has period 18. Equivalently
at exponents 2·3^i, the 3-adic depth increases once at every step,
but the missing primitive prime is exceptional only at i=1:
every i≥2 again brings a primitive prime, by Bang–Zsigmondy.

The same 7·3^j is literally the gap between squares of the
adjacent integers
`(7·3^j−1)/2,(7·3^j+1)/2`, starting with {3,4}, {10,11},
and {31,32}. The square-gap construction fixes the carrier;
the valuation and order calculations distinguish its three reads.

## What transfers and what does not

The arithmetic dictionary is: **new support**, **new marked
local precision**, and **new observed period** are different
tests. At six the answers in that order are no, yes, no. The
Gilbreath wheel witness has new omitted supports but no
height payment; so it shares loss under projection, not the
same local growth law. Likewise the arithmetic projection here
is a genuine map of cyclic clock groups, unlike attempting to
extend the old-pair sign from S₂×S₄ to anonymous S₆. Keeping
the name of the local carrier is exactly what stops those
three observations from being conflated. This is finite
arithmetic, not a new restriction on actual repeated free turns.
