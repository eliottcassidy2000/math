# The Gaussian branch through the three Moore hypotenuses

The [companion parabolic ray](PRIMITIVE-CHAIN.md) reads \(t,(t^2-1)/2,(t^2+1)/2\). There is also a different literal chain operation: multiply primitive Gaussian spinors. It preserves the hypotenuse as a multiplicative statistic and can keep the Chan–Pak sevenfold partner, but generally leaves the Moore parabolic slice.

## 1. An exact two-count tournament atlas

Use the Gaussian primes
\[
 \pi_5=2+i,\qquad \pi_{13}=3+2i,\qquad \pi_{113}=8+7i
\]
of norms the three Moore hypotenuses. They are nonassociate to their conjugates and have prime rational norms. Fix a nonzero exponent vector \((e_5,e_{13},e_{113})\) of nonnegative integers and choose one orientation \(\pi_p\) or \(\bar\pi_p\) for each present prime, using that choice for the entire exponent. The resulting \(z=m+ni\) is primitive: a common odd rational prime divisor of \(m,n\) would make both conjugate prime factors divide \(z\), which is forbidden by the choice. Its norm is odd, so its coordinates have opposite parity. Units, signs and conjugation normalize the parameter pair to \(m>n>0\); zero axes or equality are impossible for a primitive spinor of odd norm greater than one. It therefore gives a primitive triple with hypotenuse
\[
 C=5^{e_5}13^{e_{13}}113^{e_{113}}.
\]

Conversely, Gaussian unique factorization shows that these are **all** primitive triples with that hypotenuse, with \(2^{r-1}\) triples for \(r\) present primes, up to interchanging the two legs. To see the quotient precisely, normalize the orientation at the smallest present prime, removing just global conjugation; all remaining signs are independent. This is the spectral analogue of retaining a lost sign mark, not of multiplying triples coordinatewise.

The six literal strong tournament cores in [the replay](replay.js) have Hamilton counts \(5,13,113\) and \(35,91,791\); the last three are exactly the sevenfold partners. For every present prime, concatenate \(e_p\) copies of its prime-count core by ordinal sum, then concatenate the groups in increasing order of \(p\). Mark a negative orientation by placing one singleton immediately before the corresponding group. Singletons do not change the count. The resulting tournament has \(H=C\), and its ordered strong components recover both the exponent vector and all normalized sign bits. For the sevenfold output, replace the first component in the least-prime group by its strong \(7p\) core; decode its type by dividing that component count by seven. The resulting count is \(7C\), with the same data recoverable. An extension of the primitive chain by a Gaussian prime agrees exactly with increasing the corresponding component multiplicity. When a new smallest prime is introduced, normalize all sign choices by the new single global conjugation before encoding; no claim about preserving the old unmarked tournament under that recharting is made.

More generally, an odd integer \(C>1\) is a primitive Pythagorean hypotenuse iff all its prime divisors are \(1\bmod4\): the converse is the same Gaussian construction and the forward direction follows from primitivity and the inert prime obstruction. Consequently universal tournament realization of the paired targets \((C,7C)\) on *this* hypotenuse axis is exactly equivalent to realizing both \(p,7p\) at every prime \(p\equiv1\bmod4\). Multiplication handles the rest, and prime hypotenuses already force each required pair. This is a sector of Chan–Pak, not the full selector. In particular 7 never divides a primitive hypotenuse; its sevenfold partner belongs outside this Gaussian hypotenuse axis even though it has a literal tournament here.

## 2. Exactly one product edge stays on the Moore parabolic slice

If a normalized spinor on the parabolic slice has \(m-n=1\), put \(t=m+n\). Multiplication by \(a+bi\) gives coordinates \(X,Y\) with
\[
 X-Y=a-bt,\qquad X+Y=at+b .
\]
The result, after sign, axis or conjugation normalization, is back on the parabolic slice exactly when one of these two integers has absolute value 1. For a fixed multiplier with \(ab\ne0\) these are four linear tests in \(t\), not an automatic preservation law.

For \(a>b>0\) as in our three generators and \(t\ge3\), either orientation reduces to checking \(a-bt=\pm1\) for the positive orientation; the conjugate makes both relevant absolute values exceed one. For \(2+i\) the only solution is \(t=3\); for \(3+2i\) and \(8+7i\) there is none. The solution is exactly
\[
 (2+i)^2=3+4i,\qquad (3,4,5)\longmapsto(7,24,25).
\]
Thus the unique literal multiplication edge staying on the consecutive-parameter slice is from the Petersen triple to the spectrally forbidden degree-13 candidate. Its odd leg 7 is also a genuine Chan–Pak hole, even while its hypotenuse \(25=5^2\) and the sevenfold partner \(175=35\cdot5\) are physical. At the degree-57 seed no one of the three Gaussian multipliers keeps the Moore slice. This cleanly distinguishes the two notions of continuing the chain: arithmetic multiplication of a physical count and preservation of the absolute spinor gap.
