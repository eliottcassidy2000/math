# The extra sign for every earlier Fermat label, and a stride of \(4k\)

**PROVED with the same reciprocity input as [earlier phases, (11)](fermat-earlier-phases.md#all-earlier-fermat-labels-without-a-separation-assumption).**
Suppose \(n\ge7,\ k=2^n,\ P=F_n=2^k+1,\ N=(P-1)/(2k)\).
Let \(M=4k,\ B=2^{k/4},\ b_*=B-B^3\bmod P\). Then \(b_*^2=2\)
and \(b_*\) has order \(M\). Write \(C_r(a)=(a^{2^{r-1}}-1)/2^{r+1}\)
modulo \(2^r\) for odd \(a\). The result is
\[
 \boxed{\quad P\text{ prime},\quad 3\le j<n
       \quad\Longrightarrow\quad F_j^{N/2}=b_*^{-C_{n+2}(F_j)}
                                   \pmod P .\quad}              \tag{1}
\]
Squaring this gives [the order \(2k\) result](fermat-earlier-phases.md#all-earlier-fermat-labels-without-a-separation-assumption).
The proof allows earlier labels with many prime factors or repeated
factors. For \(j=n-1\), it is immediate because \(F_j=1+B^2\) has order
\(4k\) by squaring, \(M\mid N/2\), and \(2^j-2\ge n+2\), so both
sides are one. Assume \(j\le n-2\) below.

## Consequences for the actual prime rank tests

At a prime write \(F_j\in3^{l_j}\langle2\rangle\bmod P\),
so \(l_j\) is defined modulo \(N\). By (1), and since the
character takes 3 to a primitive \(M\)-th root,
\[
                  v_2(l_j)=2^j-2\quad\text{if }2^j-2<n+2.
\]
Indeed \(v_2(C_{n+2}(F_j))=2^j-2\) in this range. At \(j=1,2\)
the same valuation follows from [the lower phase identity](fermat-earlier-phases.md#the-low-digits-of-the-phase)
at \(r=3,h=3\). The valuation at 3 itself is zero.

Write \(p(a)\) for the parity of signed binary weight modulo \(P\).
For \(n=2^j-3\), e.g. \(n=61,j=6\), the rank of
\((p(3^u)+p(F_j3^u))_{u\ge0}\) at a prime is exactly \(N-2^{n+1}\).
The result at order \(2k\) gave only an upper bound at that depth.
In fact at **every** \(n\ge33\), let \(a=F_5^{2^{n-29}}\). This
is the odd leg after \(n-29\) [Pythagorean squarings](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation)
from the vertex of odd leg \(F_5\). Its phase valuation is
\(30+(n-29)=n+1\), giving exactly the same rank \(N-2^{n+1}\)
for \((p(3^u)+p(a3^u))_u\). In each case the translate polynomial
removes the indicated multiplicity at one. At a composite every
such rank is below \(N/2\) by the common tripling period.

A simultaneous choice reaches stride \(M\). Take the \(F_j\)
for \(j\ge1\) with \(v_j=2^j-2<n+2\). Append the terminal
value \(n+2\) to the list of valuations and use every label
\[
                 a=\prod_j F_j^{e_j},\qquad
                       0\le e_j<2^{v_{j+1}-v_j}.
\]
At a prime the \(M\) labels exhaust the phases modulo \(M\) once,
by determining the exponent digits from the lowest valuation up.
At \(n=33\) the five bases are \(5,17,257,65537,4294967297\)
and the respective radices are \(4,16,256,65536,32\).
Thus the [same argument for sampled rank](fermat-earlier-phases.md#the-rank-gap-survives-taking-every-m-th-step)
gives
\[
       \rho\left(\left(\bigoplus_a p(a3^{Mu})\right)_{u\ge0}\right)
             =N/M\text{ at a prime},\qquad <N/(2M)\text{ otherwise}.
\]
Indeed at a composite with \(M\nmid R=\operatorname{ord}_P3\),
the odd part of \(R\) is at most \(\varphi(P)/(4k)^2<N/(8k)\):
each of the at least two distinct prime factors has two-adic
order of its predecessor at least \(n+2\). For \(M\mid R\)
use \(R<N/2\) directly. The time dimension drops by another
factor two, and the number of required labels doubles. The
integer valuation-two Collatz lifts work for all these labels as
in the [tree and Collatz construction](fermat-earlier-phases.md#actual-tree-marks-and-actual-collatz-steps).
The uniform **exclusion** of this predicted rank is still **OPEN**.

## The doubled product and the earlier ideal

Let \(z\) have order \(M\), \(\delta=z^{M/8}+z^{-M/8}\),
\(\epsilon(a)=(-1)^{(a^2-1)/8}\), and let \(\chi\) have order \(M\)
as in [double sign](fermat-double-sign.md#doubling-the-character-order),
reducing to \(x^{N/2}\) at \(z\mapsto b_*\). For every odd integer
\(s\) we have, in the notation there,
\[
 \frac{g^s}{\sigma_s g}=\prod_{0<a<M,\ a\ {\rm odd}}
      (1-\delta\epsilon(a)z^{-a^{-1}})^{s-1-\lfloor sa/M\rfloor}.
\]
Indeed [double sign](fermat-double-sign.md#removing-the-root-of-unity-by-truncation-at-degree-eight)
proves this at 3 and gives the full \(g^M\) product. The case
\(-1\) again uses \(g\bar g=P\). The same cocycle as
[earlier phases, (5)](fermat-earlier-phases.md#one-cocycle-for-all-odd-multipliers)
applies since \(\sigma_s\delta=\epsilon(s)\delta\), so the factors
are permuted by \(a\mapsto a/s\).

Set \(w=2^{j+1}, W=2w,\ d=M/W=2^{n-j}\), divisible by four.
For a prime \(\ell\mid F_j\), take
\(\beta=2^{w/8}+2^{-w/8}\bmod\ell\). Then \(\beta^2=2\)
so \(\beta\) has order \(W\). Choose the reduction over \(\ell\)
with \(z^d=\beta\). This ensures \(\delta=\beta\).
Write \(e(a)=[\epsilon(a)=-1]\). In the preceding product at
\(s=\ell\), change indices by
\[
 i^{-1}=a^{-1}-d-(M/2)e(a),\qquad
 a=[i-d\lambda_i]_M,\quad
 \lambda_i=\left[\frac1{b(b-d)}+w e(b-d)\right]_W,\quad
 b=[-i^{-1}]_W .
\]
Indeed \(e(a)=e(a^{-1})=e(b-d)\), which gives the displayed
inverse since adding \(M/2\) to an odd unit adds \(M/2\) to its
inverse too. This replaces each factor by \(1-z^{-i^{-1}}\).
As \(\ell=1\bmod W\), the boundary factors cancel exactly as in
[the classwise change of variables](fermat-earlier-phases.md#the-correct-symbol-when-the-two-rungs-are-close).
The product with scalar 1 contributes \(z^{-C_{n+2}(F_j)}\) to
the character, by the same opposite-pair calculation. Thus we
must prove
\[
 \left(\frac{\prod_{0<b<W,\ b\ {\rm odd}}
        (1-\theta^b)^{[1/(b(b-d))+w e(b-d)]_W}}
               {\theta-\Delta}\right)_W=1,\quad
       \theta=z^d,\qquad \Delta=\theta^{W/8}+\theta^{-W/8}.     \tag{2}
\]
Indeed \(\theta\mapsto 2^{w/8}+2^{-w/8}\bmod F_j\) gives a
surjection from the quotient by \(\theta-\Delta\) to
\(\mathbb Z/F_j\). Since \(\theta^2=2\) in that quotient,
\(\theta\) is the specified rational expression in 2 there,
and \(F_j=0\). This proves the quotient identification.

For \(j=3\) use the following finite check of (2), with
\(W=32,\ F_3=257\). The possible nonzero residues of \(d\) are
4, 8 and 16, together with 0 when \(32\mid d\). The product
below equals 1 in all four cases.

    from math import prod
    z = (4 + pow(4, -1, 257)) % 257
    for d in (4, 8, 16, 0):
        def weight(b):
            return pow(b*(b-d), -1, 32) + 16*((b-d)**2//8 % 2)
        q = prod(pow(1-pow(z, b, 257), 8*weight(b), 257)
                 for b in range(1, 32, 2))
        assert q % 257 == 1

## One more level of dyadic descent

Suppose \(j\ge4\), so \(W\ge64\). The term with weight \(w e(b-d)\)
requires just a quadratic symbol. The product of \(1-\theta^b\)
over \(e(b-d)=1\) is \(2+\sqrt2\) or \(2-\sqrt2\). Indeed these
are the classes \(\pm3\) or \(\pm1\bmod8\), and each class
collapses to \(1-\theta^{bW/8}\). Both products are squares by
the sixteenth roots of unity. For the other term expand
\(1/(b(b-d))=\sum_{t\ge2} d^{t-2} b^{-t}\bmod W\).
Take \(A=d^{t-2}\) for a single summand. Thus either \(t=2,A=1\)
or \(4\mid A\). Use
\[
 S=W/8,\qquad E_v=\prod_{0<b<v,\ b\ {\rm odd}}
       (1-\theta_v^b)^{f_b},\quad f_b=A([b^{-t}]_W-1)/8,\quad
        \theta_v=\theta^{W/v}.
\]
These exponents are integral. The corresponding numerator is
\(2^A E_W^8\). The symbol of 2 at \(\theta-\Delta\) contributes
exponent \(2\sum_\ell v_\ell(F_j)(\ell-1)/W\bmod W\) in base
\(\theta\), since \(2=\theta^2\) at this ideal. The exponent is
zero since \(W^2\mid F_j-1\) and \(\ell\equiv1\bmod W\). We
therefore work at fixed symbol order \(S\).

Use denominator \(\theta-\Delta\) for \(v=W\), and
\(y_v=1-2^{w/v}\theta_v^{-1}\) for \(v=w,w/2,S\).
All quotients are \(\mathbb Z/F_j\) with the same reduction
of \(\theta_S\), as in [the preceding descent](fermat-earlier-phases.md#a-fourth-power-reduction).
Thus any numerator from the next field down can be read with
its denominator there.

Pair \(b,b+v/2\) for \(v=W,W/2,W/4\). Equal exponents yield
\(E_{v/2}\). The error is
\[
              f_{b+v/2}-f_b\equiv -At b^{-t-1}v/16\bmod S,
\]
since \((v/2)^2\) is divisible by \(W\) in all three steps.
At \(W\) the error vanishes. At \(W/2\) there is at most a
quadratic symbol, with numerator
\(U_v=\prod_{0<b<v/2,\ b\ {\rm odd}}(1+\theta_v^b)\).
At \(W/4\) there is at most a quartic symbol with the same
numerator raised to \(-At/2\), together with a possible
quadratic symbol on the subproduct \(b=3\bmod4\).
Indeed \(b^{-t-1}\bmod4\) is one or \(b\bmod4\).
This last subproduct has even dyadic valuation since it
contains \(v/8\) uniformizers with \(v\ge16\).
The denominator at this step is \(1-4\theta_v^{-1}\), whose
square root generates the unramified quadratic extension at 2,
so the quadratic subproduct is harmless by [Hilbert reciprocity,
(11)](fermat-earlier-phases.md#a-fourth-power-reduction).

For the two whole products, \(U_v^2=2\) when \(v\ge16\).
Indeed complex conjugation multiplies the product by
\(\theta_v^{-(v/4)^2}=1\), and the product with its conjugate
equals 2. At symbol order \(c=2\) or 4 this yields
\(U_v^{(\ell-1)/c}=2^{(\ell-1)/(2c)}\) at every earlier factor.
The combined exponent at \(\theta\) is
\(\sum_\ell v_\ell(F_j)(\ell-1)/c\), divisible by \(W\) since
\(W^2\mid F_j-1\). Thus both error symbols vanish.

## The last pairing with one bit less precision

It remains to treat \(E=E_S\) in the field of \(\xi=\theta_S\)
at the denominator \(1-16\xi^{-1}\). Use the additive local
pairing \(B(Y,U)\) at order \(S\) of [the earlier calculation](fermat-earlier-phases.md#the-last-dyadic-pairing).
For \(0<l<S/4\), let \(Y_l=\exp(4\xi^{-l})\),
\(a=1+S/2^{1+v_2(l)}\), and \(\sigma_a\xi=\xi^a\).
Then \(a\equiv1\bmod4\), \(\sigma_a Y_l=Y_l^{-1}\), and
\(2B(Y_l,2)=0\).

Here the exponents \(2f_b\) require one more bit than the
residue \(b\bmod S\) supplies. Under reindexing
\(ab=c+S\nu_b\), \(0<c<S\), we have
\[
 2 f_b\equiv a^t\,2 f_c + A(a^t-1)/4
                    -(S/2)(At/2)\nu_b\pmod S .
\]
This is the first-order expansion of \((c+S\nu_b)^{-t}\)
modulo \(4S\), with odd factors multiplying \(S/2\) suppressed.
The last term gives a quadratic pairing. Its numerator has
even dyadic valuation since
\(\sum_b\nu_b=(a-1)S/4\) over the odd \(b<S\).
The extension generated by the square root of \(Y_l\)
is unramified at 2 since \(Y_l\equiv1+4\xi^{-l}\bmod8\) and
\(Z^2-Z+(1-Y_l)/4\) reduces to \(Z^2+Z+1\).
The correction therefore pairs trivially. Also
\(A(a^t-1)/4\) is even. Applying covariance to \(E^2\)
leaves \(2(a^t+a)B(Y_l,E)=0\), so \(4B(Y_l,E)=0\).
The [same logarithm expansion](fermat-earlier-phases.md#the-last-dyadic-pairing)
of \(1-16\xi^{-1}\) now kills every term, including larger
\(l\) by the symbol order itself. This proves (2), and hence (1).


## The three exceptional labels

Still for \(n\ge7\), put
\[
             F_j^{N/2}=b_*^{-C_{n+2}(F_j)+\eta_j}\pmod P
\]
under the prime hypothesis. The complete list of corrections is
\[
       (\eta_0,\eta_1,\eta_2,\eta_3,\ldots,\eta_{n-1})
                  =(k,-k/2,-k/2,0,\ldots,0)\pmod{4k}.
\]
For 3 write \(a=(3^{k/2}-1)/(2k)\), odd. Two squarings give
\(C_{n+2}(3)\equiv a+3k\bmod4k\), since the successive quotients
are \(a'=a+ka^2\) and \(a'+2k(a')^2\). The
[oriented test](fermat-double-sign.md) gives exponent \(2k-a\),
which proves the first correction.

For 17 the change of variables leading to (2) still works with
\(W=16,\ d\equiv0\bmod16,\ \beta=2+2^{-1}=11\bmod17\).
Here the correction product at the prime is
\[
 \prod_{0<b<16,\ b\ {\rm odd}}
       (1-11^b)^{[b^{-2}+8 e(b)]_{16}}=2=11^2\bmod17
\]
by eight modular multiplications. Passing to the character negates
this exponent since \(17=1\bmod16\), giving \(-2M/16=-k/2\).
Finally the product of all earlier labels is \(2^k-1\), which
has trivial character as it reduces to \(-2\bmod P\). Its
\(C_{n+2}\) vanishes since \(2^k-1\equiv-1\bmod4M\).
Thus the remaining correction at 5 is \(-k/2\) too.
