# Exact first visible read of the repeated cyclotomic seam

Shannon's [connecting map formula](https://github.com/eliottcassidy2000/math/commit/1c2769a4b86c013a053ca35c3c49fb75484943c2)
uses the lower Smith counts at depth \(s\). At the **first**
nonzero depth those counts can be removed altogether.

Use \(p\) prime, \(k\ge2\), \(v\ge1\), \(D=p^{k-1}-1\), and
\(e=(p-1)p^{k-1}\). The first \(p\)-power depth at which the
connecting map of the canonical extension has nonzero image is
\[
 s_0=\max\{1,\ 1+\lfloor(v-D)/e\rfloor\}.
\]
Its image length (base-\(p\) logarithm of order) at that first read
is exactly
\[
 \begin{cases}
    v,&v<D,\\
    \min\{D,D+s_0e-v\},&v\ge D .
 \end{cases}
\]

In fact the lower cyclotomic order is
\(A=\mathbb Z_p[x]/(g_{k-1}(x))\) with
\(g_{k-1}=((1+x)^{p^{k-1}}-1)/x\).
Reduction modulo \(p\) gives \(g_{k-1}=x^D\), so \(x^D A\subset pA\).
For \(v\ge D\) this gives
\(x^vA\subset p^{\lfloor v/D\rfloor}A\).
Hence all \(D\) lower Smith factors have exponent at least
\(\lfloor v/D\rfloor\), which is at least \(s_0\) since \(e\ge D\).
In Shannon's formula
\(\ell_s=b_s-\min(D,\max(0,v-se))\), one therefore has \(b_s=D\)
through the first possible nonzero read. Before \(s_0\) the second
term equals \(D\); at \(s_0\) it is strictly smaller, yielding the
second displayed value. If \(v<D\), reduction of the lower quotient
modulo \(p\) gives dimension \(b_1=v\); \(v<e\), so the subtractive
term is zero already at depth one.

For \(p=3,k=2\), at width \(v=9\) this gives first read \(s=2\)
of length two as in the original example. More generally each new
invisible-depth band has width \(e\), independent of the unresolved
large-depth distribution of lower Smith factors.
