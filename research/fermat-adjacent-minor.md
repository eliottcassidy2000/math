# A nonzero minor at one Collatz step with small rational input

**PROVED with the [prime tail bound](fermat-prime-tail.md).**
Put \(n\ge33,\ k=2^n,\ P=2^k+1,\ X=P^{0.1317}\).
Suppose \(P\) is squarefree and no prime up to \(X\) divides it.
Use the binary version \(D(s,t)=\Delta(s,t)/Y^8\) of the
[height minor anchored at 3](fermat-height-pairing.md).
If \(P\) is composite, there is a **single positive rational**
\(x=a/b,\ 1\le a,b\le X\), such that
\[
                         \boxed{D(x,x+1)=1.}                  \tag{1}
\]
We use only pairs with \(a+b\) a unit. All divisions are modulo \(P\).
One may restrict the search to \(x=p,1/p\) for primes \(p\le X\),
and \(x=a/(p-a)\) for primes \(p\le X,\ 1\le a<p\).

At a prime all these tests vanish. For a general composite the two
earlier exits, a nonzero square root of zero or a prime divisor
at most \(X\), already give a null vector for the original matrix by
the [small-label alternative](fermat-height-pairing.md#a-deterministic-small-label-alternative).
Otherwise (1) supplies the vector by the
[projection of the minor](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector).
Thus one can impose a relation between the two labels at the original
power cutoff, after allowing fractions.

**Actual odd steps.** The bilinear form in multiplicative signs
ignores powers of 2 and 3 in either variable. For \(z=x/3\),
\[
                D\left(z,\frac{3z+1}{2^j}\right)=D(x,x+1).
\]
The same value is attained by a positive odd integer \(u\equiv z\bmod P\)
with \(v_2(3u+1)=j\), for any prescribed \(j\ge1\). Impose
\(3u+1\equiv2^j\bmod 2^{j+1}\) independently by CRT.
The small bound concerns the numerator and denominator of \(x\).
It gives no such size estimate for \(u\).

## Why the rational constraint is substantial

Here is a finite characterization which also gives counterexamples
to a purely formal argument. Use the binary vector space on primes
\(\le X\), with each positive integer supported there represented
by its vector of valuation parities. Fractions add vectors. Let \(B\)
be **any** symmetric binary bilinear form killing 2 and 3 in both
slots. Suppose every pair on the restricted list above has
\(B(x,x+1)=0\). Then
\[
 B=\sum_{p\in S}\tau_p,\qquad S\subseteq
 \{p\le X:p\text{ prime},\ p\equiv1\bmod24\},                  \tag{2}
\]
uniquely. Here for positive rationals \(u,v\) write \(u_0=u/p^{v_p(u)}\)
and similarly for \(v_0\). With \(\eta_p\) the nonsquare bit modulo
\(p\), the local form is
\[
       \tau_p(u,v)=v_p(u)\eta_p(v_0)+v_p(v)\eta_p(u_0)\pmod2.
\]
This is the quadratic read of the tame symbol. Each such form
kills every adjacent rational pair. Indeed if one input has positive
valuation the other reduces to \(1\) or \(-1\). If one has negative
valuation both have the same valuation and their unit parts agree
modulo \(p\). If both are units the assertion is immediate.
The congruence ensures that \(-1,2,3\) are squares. Thus already
\(\tau_{73}\) is a nonzero hostile example. It passes all adjacent
tests, and 73 is the first possible prime by (2).

**Proof of (2).** Comparing \(x=p\) and \(x=1/p\) yields \(B(p,p)=0\).
All labels are legal since \(p+1\) is even for odd \(p\) and its
prime factors are at most \(p\). The two small primes are in the
radical by assumption. Hence \(B\) is alternating.

Proceed in increasing order of the primes. Subtract previously
determined local forms, so that the remaining form vanishes between
all labels below \(p\). Put \(f(a)=B(p,a)\) for \(1\le a<p\)
using this remaining form. Testing \(x=a/(p-a)\) gives
\[
                     f(a)=f(p-a),
\]
since \(x+1=p/(p-a)\) and all terms on smaller labels vanish.
Also \(f(ab)=f(a)+f(b)\) when \(ab<p\).

These two facts force multiplicativity on the full group modulo
\(p\). Extend \(f\) by representatives, so \(f(-a)=f(a)\).
Induct on the positive multiplier \(b<p\), starting at one.
For any \(a\) the \(b\) distinct points \(0,a,\ldots,(b-1)a\)
on the residue circle have a consecutive gap strictly less than
\(p/b\) for \(b>1\), since \(b\nmid p\). Write this gap as
\(v\equiv\pm ua\) with \(1\le u<b\). Then \(bv<p\), so
\[
 f(u)+f(ba)=f(uba)=f(bv)=f(b)+f(v)=f(b)+f(u)+f(a)
\]
by the induction hypothesis and small-product rule. This proves the
claim. The only nonzero binary homomorphism is \(\eta_p\), since
the squares have index two. It must kill \(-1,2,3\), forcing
\(p\equiv1\bmod24\) by quadratic reciprocity. In this case subtract
\(\tau_p\) to clear the entire new row without disturbing the
previous block. The choice at each step was forced. This proves (2).

## A low-rank combination can use very few large primes

**Lemma.** Suppose a form (2) has rank at most six. Then its selected
primes above \(e^{500}\) have total reciprocal mass less than \(10^{-5}\).

The observation is that at *unselected* primes \(t\ne p\), a selected
row has
\[
                          B(p,t)=\eta_p(t)=\eta_t(p).
\]
The last equality uses \(p\equiv1\bmod4\). Across any list of \(m\)
unselected odd primes there are at most 64 possible rows, by the
rank bound. Fix such a list, of product \(Q\). In one full period
modulo \(Q\), each row pattern occupies at most a \(2^{-m}\) fraction
of the integers coprime to \(Q\), by CRT. Thus, whenever \(Q\le y\),
\[
       \#\{p\in S:p\le y\}\le 2^{7-m}y.                        \tag{3}
\]
The list need not remain confined to primes outside \(1\bmod24\).

For clarity, enough unselected primes exist even as the cutoff
grows. Let \(t_i\) be the \(i\)-th unselected prime from 5 on,
counting primes above \(X\) as unselected too. When using these
labels beyond \(X\) extend (2) by the very same local formula.
In the argument below only labels \(\le X\) will be needed for
(3), so no rank bound on the extension is assumed.
For \(1\le i\le\lfloor\sqrt{\log X}\rfloor\) we claim
\(t_i\le e^{i+6}\). Up through 1024 this follows by sieving to
20,000 and using only primes outside \(1\bmod24\). The same
small sieve gives \(t_{40}\le300\).

For \(i>1024\) use \(m=\lfloor\sqrt i\rfloor\) earlier labels.
Their log product is at most \(m(m+1)/2+6m<i\).
Taking \(y=e^i\le X\) in (3), at most \(2^{7-m}e^i\) primes
are selected. There are more than \(e^i/(4i)\) primes up to \(e^i\).
Indeed for \(a=\lfloor e^i/2\rfloor\) the central binomial
coefficient is at least \(4^a/(2a+1)\), and each prime power
contribution to it is at most \(2a\) by the floor formula for
factorials. Taking logs gives the stated inequality.
As \(2^{7-m}<1/(8i)\) for \(m\ge32,\ i<(m+1)^2\),
more than \(i\) unselected primes from 5 on remain. This proves
the induction.

In a logarithmic interval \([e^j,e^{j+1})\), \(j\ge500\),
take \(m=\max(40,\lfloor\sqrt j\rfloor)\). For each interval
meeting \(S\) the log product of the first \(m\) labels is
less than \(j\), using \(40\log300<500\) or the preceding sum.
All labels lie below \(X\). Apply (3) with \(y=e^{j+1}\).
The reciprocal mass summed over the intervals is at most
\[
     3\cdot2^7\left(1181\cdot2^{-40}
                    +\sum_{m\ge41}(2m+1)2^{-m}\right)<10^{-5}.
\]
This proves the lemma. The count from the small primes supplies
the initial restrictions. The low rank then supplies new restrictions
at every larger scale.

## Closing the rational test

Let \(r=\omega(P)\). By the large-factor hypothesis \(2\le r\le7\).
In the [projected sign coordinates](fermat-height-labels.md)
\(D(s,t)=V(s)\cdot V(t)\) on the nondegenerate \((r-1)\)-space
\(\lambda^\perp\). Its restriction to small primes has rank at most
six. The [prime tail theorem](fermat-prime-tail.md) gives, for
**each** nonzero functional on this space, reciprocal mass
greater than \(10^{-5}\) of primes in \((e^{500},X]\) where the
functional is one. In particular these prime vectors span the space.

Assume no test on the restricted list succeeds. By (2) there is
a set \(S\) as in the lemma. It cannot be empty since the restricted
form has positive rank by spanning. Let \(p\) be its smallest member.
A nonsquare modulo \(p\) between 1 and \(p-1\) has a prime factor
\(t<p\) with \(\eta_p(t)=1\). This prime is unselected and
\(D(t,p)=1\). Therefore \(V(t)\ne0\). Yet for **every**
unselected prime \(l\le X\), \(D(t,l)=0\) by (2).
The nonzero functional \(V(t)\cdot{}\) can hit only selected primes.
Their tail mass is too small by the lemma. This contradiction proves
(1).

The logic uses precisely the extra information beyond the local
identity on \(x,x+1\). The sign form has small rank *and* its
nonzero rows must keep hitting primes. Arbitrary sums of tame
symbols can have either property separately.

**OPEN.** At a prime the projected sign space has dimension zero.
The argument supplies no nonzero functional there. The remaining
task is to produce a hit or an elementary exit without assuming
compositeness.

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_adjacent_minor.py`
for the sieve and numerical bounds and the direct finite
classification on prime cutoffs through 241. The checker builds
the space of all symmetric forms killing 2 and 3, imposes the
specified adjacent tests as binary linear equations, and checks
the surviving basis of local forms.
