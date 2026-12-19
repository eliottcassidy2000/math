# Fixing the sign one squaring before the power of two

**PROVED.** Use the [earlier Pépin criterion](fermat-early-pepin.md).
For \(n\ge2\) write
\[
 k=2^n,\quad P=2^k+1,\quad D=k-n-1,\quad x_t=3^{2^t}\bmod P,
 \quad B=2^{k/4},\quad b=B-B^3,\quad A=-(3^{k/2}-1)/(2k).
\]
The signed integer \(A\) is odd by the recurrence there. Then
\[
 \boxed{ P\text{ is prime}\quad\Longleftrightarrow\quad
                         x_{D-1}=-b^A\pmod P. }                 \tag{1}
\]
Indeed \(B^4=-1\), \(b^2=2\), and \(b^{2k}=-1\) modulo \(P\).
Squaring (1) gives the earlier criterion, proving sufficiency.
Only \(A\bmod4k\) is needed, obtained with modulus \(8k^2\).
The new information is the sign at the two-term state in the
required signed-weight collapse. Whether the actual orbit can
reach that state at any \(n\ge5\) is **OPEN**. The gain over
the earlier test is one squaring.

For a direct prediction of the two positions write
\(i=B^2,\ b=2^{-k/4}(1+i)\bmod P\). Then the right side is
\(2^t(1+i)\) with
\[
 t\equiv 3k/4+(A-1)/2\pmod{2k}.
\]
At \(n=33\) the signed quotient reduces to
\(A\equiv22\,403\,564\,995\bmod4k\). The test becomes
\[
 x_{8\,589\,934\,557}\ \stackrel{?}{=}\
 2^{464\,364\,257}+2^{4\,759\,331\,553}\pmod{F_{33}}.
\]
Only the two target positions have been evaluated here.

The small cases \(2\le n\le6\) are checked directly. For \(n=2,3,4\)
the two sides of the congruence give respectively \(3,136,8224\).
For \(n=5,6\) the ordinary Pépin test fails. Henceforth suppose
\(n\ge7\) and \(P\) prime.

## Doubling the character order

Set \(r=n+2,\ M=2^r=4k,\ e=M/2\). Let \(z\) be a primitive
\(M\)-th root of unity and
\[
 \delta=z^{M/8}+z^{-M/8},\qquad
 \epsilon(j)=(-1)^{(j^2-1)/8}\quad(j\text{ odd}).
\]
Here \(\delta^2=2\) and \(\delta\mapsto b\) under \(z\mapsto b\)
since \(b^{M/8}=B\) and \(B^{-1}=-B^3\). Define the character
\(\chi(t)\) by reduction to \(t^{(P-1)/M}\) at this evaluation.
It has order \(M\), and \(\chi(-1)=\chi(2)=1\) since
\(2^{n+1}\mid(P-1)/M\).

Use the Gauss sum \(g=g(\chi)\) and automorphism \(\sigma\)
of the earlier proof, now with \(\sigma z=z^3\) and the
\(P\)-th root fixed. For odd \(j\) between 1 and \(M-1\), put
\[
 \alpha_j=\epsilon(j) z^{-j^{-1}},\qquad
 \pi_j=1-\delta\alpha_j,\qquad
 Q(T)=\prod_j(1-\alpha_jT)^{2-\lfloor3j/M\rfloor}.
\]
Inverses in exponents are modulo \(M\). We first have
\[
 G:=g^M=\prod_j\pi_j^{M-j},\qquad
 H:=g^3/\sigma g\ \in\ \mu_M Q(\delta).                       \tag{2}
\]
Here are the changes to the [factorization argument](fermat-early-pepin.md#factorization-up-to-a-root-of-unity).
The \(\alpha_j\) are all the odd powers of \(z\), since the shift
by \(e\) for a negative sign preserves the two-element fibers
modulo \(e\). The \(\pi_j\) are conjugates and their product is
\(1+\delta^e=P\). At \(z\mapsto b^l\) we have
\(\delta\mapsto\epsilon(l)b\), so \(\pi_j\) vanishes precisely
at the label \(l=j\), by the norm. The Jacobi-sum vanishing
counts therefore give the second statement of (2) just as before.

For the first, put \(U=\prod_{j<e}\pi_j\). As in that proof
\(J(\chi,\chi)/U\) is a root of unity fixed by the automorphism
of exponent \(e-1\), hence a sign. Indeed this exponent takes
\(j<e\) to \(e-j\) and preserves \(\epsilon(j)\).
The two factors at \(j,j+e\) multiply to
\(1-2(z^2)^{-j^{-1}}\), the factor at the preceding level.
Thus the first product in (2) is \(U^e\) times the corresponding
product at order \(e\). This is exactly the recursion from
\(g^2=J(\chi,\chi)g(\chi^2)\). Repeat with the preceding levels
of the earlier proof, where the scalar 2 squares at each descent.
At order two the single factor is \(1+2^k=P\), the square of the
quadratic Gauss sum.

## Removing the root of unity by truncation at degree eight

Work at a place above 2 with \(v(2)=1\). We show \(H=Q(\delta)\).
In characteristic zero use the **formal** series
\[
 V(T)=\prod_j(1-\alpha_jT)^{1-j/M}
      =\exp\left(-\sum_{s\ge1} S_s T^s/s\right),
 \qquad S_s=\sum_j(1-j/M)\alpha_j^s .
\]
As \(-\sigma\alpha_j=\alpha_{j/3}\), the exact formal identities
are
\[
 V(T)^M=\prod_j(1-\alpha_jT)^{M-j},\qquad
 V(T)^3=Q(T)(\sigma V)(-T).                                    \tag{3}
\]
We only evaluate the polynomial \(W(T)\) of terms through degree
eight of \(V\). Write \(w=W(\delta)\).

**Coefficient bound.** For \(1\le i\le8\),
\[
                v([T^i]W\cdot\delta^i)\ge5i/16.                \tag{4}
\]
To prove it set \(h=1+2\lfloor(r-1)/3\rfloor\).
There is a single \(f(X)\in(1-X^2)^{-h}\mathbb Z[X]\)
with \(S_s=f(z^s)\) for \(1\le s\le8\). In fact if
\(\alpha_j=z^a\), \(1\le a<M\), then
\[
 M-j\equiv a^{-1}+\tfrac{M}{16}(a^2-1)
 \equiv R(a)\pmod M,\qquad
 R(Y)=Y\sum_{l=0}^{\lfloor(r-1)/3\rfloor}(1-Y^2)^l
                +\tfrac{M}{16}(Y^2-1).
\]
The first congruence follows by inverting
\(a\equiv-j^{-1}+e[\epsilon(j)=-1]\), the second by
\(8\mid a^2-1\). Replacing the weights \((M-j)/M\) by
\(R(a)/M\) changes the generating polynomial by an integer
polynomial. With \(L=X\,d/dX\), the replacement gives
\[
 \frac1M R(L)\left((1-X^M)\frac{X}{1-X^2}\right).
\]
At \(X=z^s\) terms where no derivative hits \(1-X^M\) vanish.
With \(u\ge1\) such derivatives their factor after division
is \(-M^{u-1}\). At most \(h-1\) derivatives remain on
\(X/(1-X^2)\), giving the asserted common denominator.

Now \([T^i]\exp(-\sum_{s\ge1}f(X^s)T^s/s)\) has integral
power series in \(X\), by the formal product
\(\prod_{m\ge0}(1-X^mT)^{[X^m]f}\). From the exponential
expansion it is rational with denominator dividing
\[
            \prod_{s=1}^i(1-X^{2s})^{h\lfloor i/s\rfloor}
\]
up to integer constants. Multiplying by this polynomial gives
a polynomial with integral coefficients by the power series
observation, so no constant denominators are needed.
At \(X=z\), \(v(1-z^{2s})=2^{1+v_2(s)}/e\) for these \(s\).
The sums \(\sum_{s\le i}2^{v_2(s)}\lfloor i/s\rfloor\) for
\(1\le i\le8\) are \(1,4,6,13,15,21,23,38\).
Thus the valuation loss is at most \(9.5hi/e\).
Since \(h/e\le5/256\) for \(r\ge9\), this proves (4).

**Comparison.** The second identity of (3) through degree eight
gives \(v(w^3-Q(\delta)\sigma w)>1\) by (4), since every
term of degree \(i>8\) on either side after truncating \(V\)
has valuation at least \(5i/16\).
We claim also \(v(G-w^M)\ge r+1\). Take the convergent dyadic
logarithms of the two sides. Their expansions match through
degree eight by (3). In \(\log W(\delta)\) the contribution of
degree \(s\ge9\) has valuation at least
\(5s/16-v_2(s)\ge1\), by (4) applied to
\(s[T^s]\log W=[T^s]TW'/W\).
In \((\log G)/M\) the terms are \(-S_s\delta^s/s\).
Here \(v(S_s)\ge-1\). Indeed for \(s=2^u v'\) with \(v'\)
odd and \(u<r-1\), group the indices modulo \(M/2^u\).
When \(u>0\) the signs disappear and the grouped weights
are \((2^u+1)/2-j/(M/2^u)\). Pairing indices separated
by half this reduced modulus gives opposite roots and a
weight difference of \(1/2\), also valid directly for \(u=0\).
For \(u\ge r-1\) all roots agree and the total weight is
\(M/4\). Thus the tail valuations are at least
\(s/2-1-v_2(s)\ge1\). Both \(w^M\) and \(G\) differ from
1 by valuation strictly above one, by repeated squaring for
\(w\) and the recursion of (2) for \(G\). The logarithm
preserves the valuation of the difference there, proving the claim.

As in [the preceding normalization](fermat-early-pepin.md#3-fixing-the-last-sign-at-2),
choose the nearest \(\eta\in\mu_M\) to \(g/w\).
The valuations of the other root differences sum to at most
\(v(M)=r\), so \(g=\eta w+2u\) with \(v(u)\ge0\).
The automorphism \(\sigma\) preserves this place and fixes the
residue field, by total ramification over the odd-root extension.
Since \(\sigma\eta=\eta^3\), \(w,Q(\delta)\) reduce to 1,
and \(3u-\sigma u\) reduces to zero, we obtain
\(v(g^3-Q(\delta)\sigma g)>1\). Every nonidentity element of
\(\mu_M\) differs from 1 by valuation at most one. Thus (2)
gives \(H=Q(\delta)\).

## The exponent modulo the doubled order

Reduce at a prime above 3. Frobenius gives
\(H=\chi(3)^{-3}\). We compute \(Q(\delta)\) there.
For \(m\) a power of two divisible by 8, let
\(R_m=\{1\le j<m:j\equiv1,3\bmod8\}\).
Write \(u_j=1-\delta\alpha_j\), indices modulo \(M\).
In this characteristic \(\delta^2=-1\), so
\[
          u_j^3=u_{j/3},\qquad
          u_{e-j}=\epsilon(j)\delta z^{j^{-1}}u_j.
\]
Pair each \(j\in R_M\) with \(e-j\bmod M\), using
\(c_j=2-\lfloor3j/M\rfloor\) for the product exponents,
always on least positive representatives.
For \(j\in R_e\) put \(f_j=\lfloor3j/e\rfloor\). The four
exponents at \(j,e-j,j+e,2e-j\) are

| \(f_j\) | \(c_j\) | \(c_{e-j}\) | \(c_{j+e}\) | \(c_{2e-j}\) |
|---:|---:|---:|---:|---:|
| 0 | 2 | 1 | 1 | 0 |
| 1 | 2 | 2 | 0 | 0 |
| 2 | 1 | 2 | 0 | 1 |

After the pairing, the surviving powers of \(u_j,u_{j+e}\)
have exponents \((3,1),(4,0),(3,1)\) respectively.
The product of the cubes \(\prod_{j\in R_e}u_j^3\) takes
one factor at each index \(l\in R_M\) for which
\([3l]_M<e\), by Frobenius. The remaining single factors
supply the complement. Hence the full contribution of these
\(u\)'s is
\[
 \prod_{j\in R_M}u_j
   =\prod_{j\in R_e}(1+z^{-2j^{-1}})=i\delta,
                    \qquad i=z^{M/4}.
\]
Indeed inversion permutes \(R_e\). For a primitive \(m\)-th
root \(y\), the product \(\prod_{j\in R_m}(1-y^{-j})\)
reduces to its counterpart for \(y^2,m/2\) by pairing
\(j,j+m/2\) until \(m=8\), where it equals \(i\delta\)
for the compatible roots used here. The plus product above
has the same value by the same pairing at its first step.

The pairing scalars have exponent sum
\(\sum_{j\in R_e}(1+f_j)=e/2-1\).
Indeed \(3j-ef_j\) permutes \(R_e\), so
\(\sum f_j=2\sum j/e=e/4-1\).
Over the class \(j=3\bmod8\) alone, \(\sum f_j=e/8\)
by the same calculation since the images form the class
\(1\bmod8\). Thus the product of the \(\epsilon\)-signs
is 1. The powers of \(\delta\) cancel the extra \(\delta\)
from \(i\delta\). Since \((j+e)^{-1}=j^{-1}+e\bmod M\),
we get
\[
 Q(\delta)=z^{e/2+\sum_{R_e}j^{-1}
                  +\sum_{R_e}j^{-1}f_j+eN},\qquad
               N=\#\{j\in R_e:f_j=2\}.
\]
Here \(\sum_{R_e}j^{-1}\equiv e/2\pmod M\).
In fact the inverses modulo \(e\) sum to
\(e(e-4)/8\equiv-e/2\pmod M\).
The extra \(e\)'s on lifting to \(M\) occur in pairs under
inversion modulo \(e\), except for the fixed points
\(1,1+e/2\) in \(R_e\). Just the second needs the extra \(e\).

Finally, put \(d_j=3j-ef_j\) and expand
\[
   3^{e/4}=\prod_{j\in R_e}(1+ef_j/d_j)\pmod{2e^2}.
\]
After subtracting 1 and multiplying by \(3/e\), the linear
terms give \(\sum j^{-1} f_j+e\sum f_j^2\bmod 2e\),
since \(3/d_j=1/j+ef_j/(j d_j)\).
The quadratic terms add \(e\binom{c}{2}\), where
\(c=\#\{j:f_j=1\}=e/4-1-2N\). Consequently
\[
 -3A\equiv\sum_{R_e} j^{-1}f_j + e c(c+1)/2
          \equiv\sum_{R_e} j^{-1}f_j+eN\pmod M .
\]
This gives \(\chi(3)^{-3}=z^{e-3A}\), hence
\(\chi(3)=-z^A\), since cubing permutes the \(M\)-th roots
and they remain distinct above 3. Reduction at \(z\mapsto b\)
proves (1).

## Reproduction

    python3 -B 04-computation/experiments/fermat_double_sign.py
    python3 -OB 04-computation/experiments/fermat_double_sign.py

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_double_sign.py)
tests the stated small cases and both signs of the target on the
actual trajectory through \(n=12\). It checks the normalization
against an independent dyadic root calculation for \(3\le n\le6\).
For \(n=7,8\), it computes the eight nonconstant terms by Newton's
recursion and checks (4) and both valuation comparisons directly.
For \(3\le n\le8\) it also reduces \(Q(\delta)\) modulo 3 in the
full cyclotomic ring. These product controls assume no further
prime.
