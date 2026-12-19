# The Fermat carry comparison at half the first return is constant or nearly balanced

**PROVED.** Write \(k=2^n,\ Q=2^k,\ P=Q+1,\ H=\langle2\rangle\)
modulo \(P\), \(J=1+2^{k/2}\) and \(n\ge3\). Use the first
return \(c=\min\{j>0:3^j\in H\}\) and \(z=3^{c/2}\bmod P\)
from the [half-return weight theorem](fermat-carry-half-return.md).
Let \(h(r)\) be the parity of the popcount of \(r-1\) for
\(1\le r<P\). The [recursive carry comparison](fermat-carry-correlation.md)
over all nonzero starts is
\[
 B_s(r)=\bigoplus_{j=0}^{s-1} \big(w(3^jr)\bmod2\big)
                  \ \oplus\ h(r)\ \oplus\ h(Jr)
       =h(3^s r)\oplus h(Jr),
\]
where \(w\) is minimum signed binary weight. The equality
telescopes by the [tripling identity](fermat-rule90-tripling.md).

* At a prime \(B_{c/2}\) is constant.
* At a composite, for \(n\ge33\), **each bit occurs on more than
  \(36.7\%\) of starts** in \(B_{c/2}\). The proportion of each
  bit is \(1/2+O(2^{-n/2})\) as \(n\to\infty\).

The same proportions hold on the quotient by rotations, since
\(h(2r)=1+h(r)\) and every nonzero orbit of doubling has size
\(2k\). They hold over any \(P\) consecutive odd legs on the
[Pythagorean spine](fermat-spine-twins.md) after omitting the
zero residue, and replacing 3 by \(3/4\) preserves the comparison.
The statement averages over starts. It supplies no guarantee
for a particular one.

This combines two results with different observables. The
[correlation gap](fermat-carry-correlation.md) controls every
block length at a composite, including the prescribed
\(L=Q/(4k)\). The stronger estimate here is at the **moving**
time \(c/2\), equal to \(L\) at a prime but strictly smaller
at a composite. **OPEN** whether one can force any variation
at the prescribed time for every \(n\ge33\) without a prior
compositeness assumption. Such a result would force
[rank deficiency](fermat-carry-moment-ranks.md).

## A general bound by two-digit differences

Set \(f(0)=0,\ f(x)=(-1)^{h(x)}\) otherwise, on the cyclic
group modulo \(P\). Normalize the real inner product by dividing
the sum over this group by \(Q\), so \(\|f\|_2=1\). Define
\[
 C(d)=\sum_{x\bmod P} f(x)f(x+d),\qquad
 m(a)=\min_{0\le i<j<k}w\big(a(2^j-2^i)\big).
\]
For **every unit** \(a\) and every translate \(b\),
\[
 \left|\frac1Q\sum_x f(x) f(ax+b)\right|
 \le 3\left(
 \frac1{\sqrt k}+\frac5k+\frac1{\sqrt Q}
 +\sqrt{\frac1k+2^{1-\lfloor m(a)/3\rfloor}}\right).           \tag{1}
\]
Translation is additive in this estimate. For the desired
comparison take \(a=z/J,\ b=0\) and change variables \(x=Jr\).

First, for \(d\ne0\),
\[
               |C(d)|/Q\le 2^{1-\lfloor w(d)/3\rfloor}.         \tag{2}
\]
Indeed the [two-by-two transfer, equation (2)](fermat-carry-correlation.md#a-transfer-calculation-for-1)
writes \(C(d)/Q\) as a trace of a product, with one factor
per one in the switch word \(E\) of \(d\). The maximum absolute
row sum is at most one per factor and at most \(1/2\) per three
successive factors, while the trace costs at most two. The
[carry rule](fermat-rule90-tripling.md#2-the-exact-update-with-carries)
\(q_l=E_l(1-q_{l+1})\) and \(w(d)=\sum_l q_l\) give at least
\(w(d)\) factors.

Let \(Tg(x)=k^{-1}\sum_{j<k}g(x+2^j)\) and \(g(x)=f(ax+b)\).
The adjoint \(T^*\) uses negative shifts. Expanding its norm
square gives \(1/k\) from equal indices. The remaining terms
are averages of \(C(a(2^j-2^i))/Q\). Thus
\[
                 \|T^*g\|_2^2\le 1/k+2^{1-\lfloor m(a)/3\rfloor}.
\]

The same shifts have a different effect on the unscaled word. We claim
\[
                 \|(T+1/3)f\|_2\le k^{-1/2}+5/k+Q^{-1/2}.       \tag{3}
\]
To see this take \(x\) uniform on \(1,\ldots,Q\), whose \(x-1\)
has \(k\) independent fair bits. Extend them above position \(k-1\)
by further independent bits. Let \(R_j\) count the run of ones
starting at bit \(j\) toward higher positions, and \(Z_j=-(-1)^{R_j}\).
Except for the event of a carry beyond the word,
\(f(x+2^j)=f(x)Z_j\). This event has probability \(2^{j-k}\),
so replacing all shifts in the average costs at most
\[
              \frac2k\sum_{j<k}2^{(j-k)/2}<5/k
\]
in root mean square. At the omitted site zero the cost is at
most \(Q^{-1/2}\).

When bit \(j\) is zero, \(Z_j=-1\), and otherwise \(Z_j=-Z_{j+1}\).
Thus \(\mathbb EZ_j=-1/3\), and conditioning successively on
higher bits gives
\(\operatorname{Cov}(Z_i,Z_j)=(8/9)(-1/2)^{j-i}\) for \(i\le j\).
The variance of the average is at most \(1/k\) by the alternating
sum with decreasing absolute terms. This proves (3).
Finally use
\[
    \tfrac13\langle f,g\rangle
    =\langle(T+1/3)f,g\rangle-\langle f,T^*g\rangle
\]
and Cauchy–Schwarz to get (1).

## Why the moving multiplier qualifies

At a prime \(z\in JH\), so \(f(zr)f(Jr)\) is constant on
nonzero starts. At a composite \(z^2=1,\ z\ne\pm1\).
More generally take **any** such nonglobal square root of one.
For \(d=2^j-2^i\) as above, \(d\) is a unit since 2 has order
\(2k\) at every prime divisor of \(P\). Put
\[
                  Y=d/J,\qquad X=zY.
\]
Then \(X^2=Y^2\) and \(X\ne\pm Y\). Since \(J^2=2^{1+k/2}\),
\(J^{-1}\) has weight two and \(w(Y)\le4\). Thus the
[paired bound, equation (2)](fermat-carry-half-return.md)
gives, uniformly in \(i,j\),
\[
                   m(z/J)\ge25\quad(n\ge33),\qquad
                   m(z/J)\gg (n/\log(2n))^2 .
\]
Using 25 in (1) bounds the absolute bias by less than \(0.266\)
for \(k\ge2^{33}\). Asymptotically the second term inside the
square root is \(o(1/k)\), giving \(O(2^{-n/2})\).
Since the bias is the difference between the two proportions,
this proves the assertions. The unit check on \(d\) is essential because
a nonunit could erase the difference between two signs.

The proof also gives the same bounds for \(a=z\), by taking
\(Y=d\). Hence dilations by any two square roots of one not
equal up to global sign give nearly orthogonal words, even if
each is translated independently. This comparison retains the
relative signs that a global count over all rotation cycles loses.

## Finite controls

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/fermat_carry_paired_correlation.py)
beside the original transfer checker.

    python3 -B 04-computation/experiments/fermat_carry_paired_correlation.py
    python3 -OB 04-computation/experiments/fermat_carry_paired_correlation.py

It checks the norm estimate on the full words of widths
6, 8, 10, 12 and 16 and compares the shifted norms from direct
sums against the transfer formula for unit multipliers among
\(1,3,J,13\) with translate 7. The first returns are certified
by the [half-return checker](../04-computation/experiments/fermat_carry_half_return.py).
For \(n=3,4,5,6\), enumerating all unordered pairs of distinct
bit positions gives minimum weights \(1,1,7,16\) respectively
for the normalized half-return lags. No claim of weight 25 is
made for those indices. At the nondyadic width 6, modulo 65,
the square root 14 is neither global sign but fixes the lag
\(15=2^4-1\). The numerical bias bound at \(n=33\) uses rational
upper estimates only and does not evaluate the orbit there.
