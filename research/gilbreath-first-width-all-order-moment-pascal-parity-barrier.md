# First width where m fixed gap moments can leave a mod-four ambiguity

Fix the first two integer top entries and the last entry. Compare two Gilbreath triangles with the same complete comparison sheet (including ties) and the same top parities. Require that the indexed gaps have equal moments of orders 0 through m (order 0 is the span). For m≥0 set Q to the least power of two ≥m+2.

**The earliest width at which such data can fail to determine the apex mod 4 is Q+2.** Necessity holds on every comparison sheet. Sufficiency can be realized in strictly increasing odd-tailed integer rows beginning at 2,3. It does not claim exact apices 1 and 3 or require the later entries to be prime.

## Integer kernel and exact all-width test

Index the width-n rows by 0,…,n−1. Write their even difference as 2v and put V(X)=Σ v_i X^i. Since both endpoints are fixed, the signed gap-difference polynomial divided by 2 is (1−X)V(X)/X. Vanishing indexed moments of orders 0 through m is equivalent to vanishing derivatives through order m at X=1, using the triangular change from powers to falling factorials. Together with the first two pins and last pin, this is exactly
```
V(X) = X²(1−X)^m W(X),     W ∈ Z[X],     deg V≤n−2.
```
Division is integral since the divisor has unit leading coefficient. Thus shifts X^j(1−X)^m, 2≤j≤n−2−m, are an integral basis of allowed top differences divided by 2.

On a common sign sheet, the apex is linear in the top entries. Its coefficient at i has parity binom(n−1,i): signs only change the weights of paths, not their number, and a tied comparison may use the same arbitrary sign in both triangles. The mod-two evaluation on the shift at j is
```
Σ_i binom(m,i) binom(n−1,j+i) = binom(n−1+m,j+m).
```
The equality is Vandermonde over the integers (and only parity is used here). This binomial is odd precisely when a=j+m and b=n−1−j have disjoint binary bits, by multiplying the factors (1+X)^(2^r)=1+X^(2^r) over F₂.

If n≤Q+1, both a and b are below Q and both are at least Q/2: a≥m+2, b≥m+1, and m+2>Q/2. Therefore they share the Q/2 bit. At n=Q+2 take j=Q−m, so a=Q and b=m+1<Q, and the bits are disjoint. This proves the exact threshold. Examples: m=0 starts at width 4; m=1,2 at 6; m=3,…,6 at 10; m=7,…,14 at 18.

## Physical realization in the integer model

Choose the all-increasing collar on the pinned prefix 2,3, with enough slack in every unpinned comparison. One explicit construction uses the [rowwise positive collar](https://github.com/eliottcassidy2000/math/blob/ed1a97d08388f2752192c9c3d93792881765325a/research/gilbreath-pinned-prefix-positive-collar.md): set the apex and every free first entry to the required parity representative plus a common sufficiently large even multiple. Every unpinned lower cell (the output of its comparison) grows at least by that multiple. The only pinned comparison is 2<3, untouched by the perturbation. Add twice the distinguished basis shift in the top row. The finitely many changes on the original linear sign sheet have a fixed bound independent of the collar slack; taking slack larger than this bound retains every sign. The first two entries, final entry and all top parities are unchanged. The apex then differs by 2 modulo 4 exactly as certified above.

For two fixed gap moments an actual all-prime example at width six was found independently in the [seminal width-six second-moment witness](https://github.com/eliottcassidy2000/math/blob/9fccbaef15c694d647267af1f976ca0041818163/research/riemann-gilbreath-second-moment-prime-2-alias.md); those rows skip primes. This exact parity barrier gives no all-prime construction at higher m.
