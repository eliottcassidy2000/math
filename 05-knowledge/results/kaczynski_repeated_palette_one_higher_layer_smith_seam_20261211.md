# Repeating a palette read moves one Smith digit across the first ramified seam

Extend Euler's repeated scalar \(S_t(q)^u\), where
\(S_t=(q^t-1)/(q-1)\), on the \(m\)-clock.
Write \(d=\gcd(t,m)\), \(n=m/d\), \(a=v_p(d)\),
and suppose \(p\mid n\). Put \(r=u-1\).
After removing the free part, Euler's saturation reduces
the \(p\)-primary torsion to multiplication by
\(S_d(q)^r\) on
\[
       H=(q-1)S_n(q^d).
\]
The other multiplier \(S_{t/d}(q^d)^u\) is a unit here:
modulo \(p\), if the value of \(q^d\) is 1 its evaluation
is \(t/d\), a unit; otherwise its multiplicative order
divides the prime-to-\(p\) part of \(n\), coprime to \(t/d\).

## All nontrivial Teichmüller components

Write \(p^c\parallel n\) and \(d_0=d/p^a\). Split over an
unramified extension \(O\), and consider a Teichmüller
root \(\omega\) with \(\omega^{d_0}=1\) but \(\omega\ne1\).
In \(q=\omega y\) coordinates the saturated clock part
is \(S_{p^c}(y^{p^a})\) up to units, while \(S_d(q)\)
is a unit times \(y^{p^a}-1\).
The substitution \(Z=y^{p^a}\) makes the quotient free
of rank \(p^a\) over \(O[Z]/S_{p^c}(Z)\).
Thus each such component contributes exactly \(p^a\)
copies of the stationary binomial Smith list of
\((Z-1)^r\) on that order. This holds at every height \(c\).

## The trivial Teichmüller component at the first higher layer

Suppose now \(c=1\), and \(a,r\ge1\). At \(\omega=1\) the
saturated ring is
\[
 R=\mathbb Z_p[T]/\bigl(T\Phi_{p^{a+1}}(1+T)\bigr).
\]
It is the pullback of \(\mathbb Z_p\) and the cyclotomic
DVR \(E=\mathbb Z_p[\pi]\), \(\pi=\zeta_{p^{a+1}}-1\),
along their common residue field \(\mathbb F_p\).
The multiplier is \(S_{p^a}(1+T)^r\) up to a unit.
It evaluates to \(p^{ar}\) on the scalar branch and
has DVR valuation \(b r\) on the other branch, where
\(b=p^a-1\), by the valuation of
\(((1+\pi)^{p^a}-1)/\pi\).
Let \(e=(p-1)p^a\), and let the ordinary DVR Smith
profile be that of \(E/\pi^{br}\), with largest exponent
\(h=\lceil br/e\rceil\). The pullback's actual profile
is obtained by:
- taking the DVR profile and the scalar exponent \(ar\);
- replacing **one** occurrence of \(h\) and the scalar
  exponent \(ar\) by \(h-1\) and \(ar+1\), omitting
  an exponent zero.

**Why exactly one digit moves.** The kernel of the scalar
projection in \(R\) is \(\pi E\); after imposing the
multiplier its quotient is \(\pi E/\pi^{br+1}E\).
A generator lifting the scalar branch is \((1,1)\).
Its order relation at \(p^{ar}\) is coupled to
the element \(A-p^{ar}\) of the kernel quotient, where
\(A=S_{p^a}(1+\pi)^r\).
It has valuation \(br\) since \(e\,ar>br\).
Dividing by \(\pi\) puts it at valuation \(br-1\)
in \(E/\pi^{br}\). This is a nonzero order-\(p\) element
in \(p^{h-1}\) times the group, and hence can be moved by
an additive automorphism to \(p^{h-1}\) times one generator
of exponent \(h\). On those two generators the relation
matrix has determinantal valuations \(h-1\) and \(h+ar\):
the relations are \(p^h z=0\) and
\(p^{ar} x+p^{h-1}z=0\), up to units. Its Smith
exponents are exactly \(h-1,ar+1\), as claimed.
All other DVR factors are untouched.

For example \(p=3,m=9,t=3,u=2\) gives
\(\mathbb Z_3^2\) free and torsion
\(\mathbb Z/9\oplus\mathbb Z/3\),
not three independent order-three digits.
This is a specific repeated-clock comparison beyond
the squarefree Gaussian-binomial formula, not a
claim for the remaining trivial component at arbitrary height.

## Arbitrary clock depth in a larger repeat window

The first-layer result in fact gives **all** clock depths
when \(r\le p(p-1)\), not only \(c=1\). For the trivial
Teichmüller component switch the quotient order, putting
\(A_0=S_{p^a}(1+T)\) and
\(Y=(1+T)^{p^a}-1=T A_0\). Work first in
\(\mathbb Z_p[T]/(A_0^r)\), a free module of rank
\(r(p^a-1)\). Its nilpotent \(Y\) satisfies \(Y^r=0\).
The clock matrix is multiplication by
\[
 T\prod_{j=1}^c\Phi_{p^j}(1+Y).
\]
Whenever \((p-1)p^{j-1}\ge r\), the leading monomial of
\(\Phi_{p^j}(1+Y)\) vanishes. Its remaining coefficients
are divisible by \(p\), and its constant term is \(p\).
So it is **exactly \(p\) times a unit inside this order**,
since the other normalized terms are multiples of \(Y\).
No integral character splitting is needed.

For general \(r\), if \(s\) counts the levels with
\((p-1)p^{j-1}<r\), only \(\min(c,s)\) actual clock
levels remain. The others translate each exponent by
\(c-\min(c,s)\), including the unit factors padded to rank
\(r(p^a-1)\). In particular for \(r\le p(p-1)\) there is
at most one early level. If none remains, use the scalar
\(T\)-only list; otherwise use the one-layer seam formula
above and add \(c-1\) to every padded exponent.
For example at \(p=3,a=1,r=4,c=3\) the exponents of
this component are \(2,3,3,3,3,3,4,7\).
The high clock tail is scalar even though the early layer
is genuinely nonsplit.
