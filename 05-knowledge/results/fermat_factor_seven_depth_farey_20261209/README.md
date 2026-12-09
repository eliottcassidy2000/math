# Reverse engineering Fermat factors: a seven-depth bound and a Farey seam

This extends the [older cubic dyadic budget](../fermat_dyadic_budget_cullen_woodall_20261207/DYADIC-BUDGET.md)
and [Fermat circle criterion](../fermat_circle_cap_20261203/README.md).
The [recent twin-clock cutoff](../aliquot_dyadic_twin_sandwich_18_20261209/README.md)
holds on a different number. Its fixed factors 29 and 53 cannot become
a fixed-prime cover of Fermat values: the values are pairwise coprime.
Only five Fermat primes are known; [Fermat Search](https://www.fermatsearch.org/)
tracks the arithmetic of later entries. This note does not exclude them all.

## 1. All proper factor pairs, not only semiprimes

Put \(L=2^n\) and \(N=2^L+1\). If \(N=pq\) with \(1<p\le q<N\)
(the factors need not be prime), then for \(n\ge2\)
\[
        n+2\le v_2(p-1)=v_2(q-1)=t
        \le \left\lfloor \frac{2L-1}{7}\right\rfloor.
\]
The lower bound is [Euler–Lucas](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf):
on every prime divisor, the order of 2 is \(2L\); the prime is thus
1 mod 8 and 2 is a square there, so the order divides half its predecessor.
The congruence passes to products of prime factors. If the valuations of
\(p-1,q-1\) differed, the smaller one would be exactly \(v_2(pq-1)=L\),
impossible because \(p,q<N\).

Write \(D=2^t,\ p=1+Dr,\ q=1+Ds\) for positive odd \(r\le s\).
Also \(L>2t\) by the size of the product. Then
\[
 r+s=Dh,\qquad rs+h=2^{L-2t},\qquad h\text{ odd and positive}.
\]
The basic estimate \(rs\ge r+s-1=Dh-1\) gives \(2^{L-2t}\ge Dh\);
therefore \(d=L-3t\ge0\) and \(h\le 2^d\). For a Fermat exponent
\(L=2^n\), equality \(d=0\) is impossible.

**Near-cube classification for any exponent \(L\).** Within this
positive, equal-depth factor-pair setup, assume \(d>0\) and \(t\ge2d\).
The only two outputs are
\[
 (L,t,p,q)=(10,3,25,41),\qquad(14,4,113,145).
\]
Indeed put \(B=2^d\) and eliminate \(s\):
\[
 D(rh-B)=r^2-h.
\]
Since \(s\ge Dh/2\) and \(rs<DB\), one has \(rh<2B\). If \(h\ge3\),
then \(r^2<D\) and \(h<D\) as \(D\ge B^2\), so \(r^2-h=0\) by
divisibility. This would imply \(rh=B\), impossible by parity.
Thus \(h=1\). For \(r=1\) the equation is impossible, and otherwise
\(r-B\) is positive, odd and less than 4 (use \(r<2B\)).
Writing \(D=2^uB^2\), \(u\ge0\), the two possibilities give
\[
 r=B+1:\;2^u=1+2/B,\qquad
 r=B+3:\;3\cdot2^u=1+6/B+8/B^2 .
\]
They force respectively \((B,u)=(2,1),(4,0)\); the second uses
\(r<2B\) to get \(B\ge4\). Substitution gives the two displayed pairs.

Neither exponent 10 nor 14 is a power of two. Therefore for a Fermat
factorization \(t<2d=2(L-3t)\), i.e. \(7t\le2L-1\).
In particular any prime factor below \(N\) satisfies the ceiling.
This strengthens the original one-third depth limit and excludes all
composite factorizations at \(n=2,3,4\); \(F_0=3,F_1=5\) are immediate.
At \(n=5\) the interval first opens, to \(t=7,8,9\), and 641 actually
attains 7. The interval widens thereafter; this is not a cutoff for
Fermat primality. The near-cube exception \(2^{10}+1=25\cdot41\) is
the precise connection to the earlier 41: it is the reflected neighbor
of \(2^{10}=1000+24\), not a factor of any \(F_n\).

## 2. The Euler factor in the same Gaussian and carry frames

Let \(U=2^{L/2}\), so \(N=U^2+1\).
Every factor pair can be represented as the norms of Gaussian factors
of \(U+i\), by assigning the prime powers inside \(U+i\). Its
conjugate is coprime to it at all odd primes (their difference is 2i).
Writing the factors \((a-bi)(c+ei)\) gives
\[
 ac+be=U,\qquad ae-bc=1.
\]
The second identity says the two rational slopes \(b/a,e/c\)
are unimodular neighbors, not independent decompositions. For \(F_5\),
they are \(4/25\) and \(409/2556\), because
\[
 (25-4i)(2556+409i)=65536+i.
\]
The corresponding norm-conserving reflection gives the second circle
point \((62264,20449)\) of the earlier cap note. It also puts the
old positive integer carry \(h=409\) on the same Gaussian coordinate.

There is an exact criterion for this last coincidence. If the first
factor has \(b=U/D^2\), then the second imaginary coordinate \(e\)
equals the arithmetic carry \(h\) **iff** \(a=r^2\). To see this, read
\(e=(bU+a)/p\) from division, while
\[
 p h D^2=p(p+q-2)=(p-1)^2+U^2,\qquad bU D^2=U^2 .
\]
Consequently this anchored pattern requires
\(r^4+b^2=1+Dr\), so \(r\mid b^2-1\). At the Euler anchor \(b=4\),
the odd options are \(r=1,3,5,15\); they give \(D=16,32,128,3376\).
Since \(U=bD^2\) means \(L=4t+4\), the only Fermat exponent in these
options is \(L=32\). The geometry explains Euler's witness and proves
that **this fixed Gaussian anchor cannot bootstrap a proof for later
indices**. Any successful version here must change the anchor or
relax the condition equating the two carry readings.

`node replay.js` checks the two exceptional exponent pairs,
42 small factor pairs, and the F5 Farey/carry calculation.
