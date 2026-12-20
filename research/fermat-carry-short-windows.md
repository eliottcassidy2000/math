# A short spatial carry window along polynomially many prescribed blocks

**PROVED.** Let \(n\ge4,\ k=2^n,\ Q=2^k,\ P=Q+1,\ L=Q/(4k)\).
Define the odd exponent from the
[early orientation theorem](fermat-early-pepin.md)
\[
        a\equiv-\frac{3^{k/2}-1}{2k}\pmod{2k}.
\]
Use one bit of the actual [Rule 90 carry update](fermat-rule90-tripling.md#2-the-exact-update-with-carries).
Write \(q_i(x)=[1/3<\{2^i x/P\}<2/3]\) and set
\[
       D_i(x)=q_i(x)\oplus q_{i+1}(x).
\]
Thus \(D_i(x)=E_{i-1}(3x)\oplus E_{i-1}(x)\) for the odd carry
state \(E\). Spatial indices are read modulo \(k\).

Let \(\ell\) be least with \(2\cdot3^\ell\ge k+1\), and put
\(T=\lceil8(k+1)^2/(n-2)\rceil,\ N=T+3k\). Then
\[
 \boxed{\quad P\text{ prime}\quad\Longleftrightarrow\quad
 D_{-aj}(3^{2Lj+t})=0
 \quad (0\le j\le N,\ 0\le t<\ell).\quad}                     \tag{1}
\]
The same criterion holds on **every** interval of \(N+1\)
consecutive nonnegative block indices. In particular a composite
forces a nonzero update in each such interval. The clock \(2L\)
is fixed. There is no unknown period or second initial orbit.

At \(n=33\) this uses 21 tripling updates per block. The block count
is still enormous, but polynomial in the bit width instead of the
exponential count in the [alternation test](fermat-two-orbit-carries.md).
The observable changes. It follows one moving spatial index and
does not bound the first equality of the aggregate bits \(U,W\).
Computing the first full block still requires the prescribed
large power. This gives no speedup over Pépin's test.

**OPEN.** It remains to force even one such update for every
\(n\ge33\) without assuming compositeness. The next argument
isolates a new necessary condition for all windows to stay quiet,
using an integer recurrence independent of a period bound.

## 1. Quiet windows force small integer representatives

Write \(|x|_P\) for distance to zero modulo \(P\). The two middle
thirds defining \(D_0\) are disjoint and together cover exactly
\(|x|_P>P/6\). There are no boundary cases because \(P\) is
coprime to 6. From a point of distance less than \(P/6\),
tripling exactly triples the distance. It follows that
\[
 D_0(3^t x)=0\quad(0\le t<\ell)
      \quad\Longleftrightarrow\quad |x|_P<P/(2\cdot3^\ell).
\]
Put \(u=2^{-a}3^{2L}\bmod P\). The reads in (1) are exactly
\(D_0(3^t u^j)\), obtained by spatial rotation of the actual
orbit. If \(P\) is prime then \(u=1\) by the early orientation,
which gives the stated zeros. Conversely, a quiet interval
starting at block \(j_0\) gives least absolute representatives
\[
 r_j\equiv u^{j_0+j}\bmod P,\qquad |r_j|<P/(k+1),\qquad
                             0\le j\le N.                     \tag{2}
\]

## 2. A small recurrence and its integral lattice

In this step \(u\) can be **any unit** satisfying (2).
There are \(3\cdot2^{k-1}>P\) polynomials of degree below \(k\)
with constant coefficient in \(\{0,1,2\}\) and other coefficients
in \(\{0,1\}\). Two agree at \(u\) modulo \(P\). Subtract and
remove any initial power of \(X\) to obtain
\[
 F(X)=\sum_{i=0}^d c_i X^i,\quad F(u)=0\bmod P,\quad
 c_0c_d\ne0,\quad 1\le d<k,\quad \sum|c_i|\le k+1 .
\]
No nonzero constant of that size vanishes. Consequently
\(\sum_i c_i r_{j+i}\) is divisible by \(P\) and strictly smaller
in absolute value, hence zero for every available shift.
Extend the sequence by this recurrence over the rationals.
Its monic minimal recurrence polynomial \(f\) divides \(F\), by
Euclidean division, and has degree \(1\le s\le d\) and nonzero
constant term.

Let \(v_j=(r_j,\ldots,r_{j+s-1})^\top\) and let \(A\) be the
companion matrix with \(Av_j=v_{j+1}\). The integer matrix
\(H=[v_0,\ldots,v_{s-1}]\) is invertible. Otherwise a nonzero
linear combination of fewer than \(s+1\) consecutive shifts
would vanish in its first \(s\) entries, hence everywhere by
the recurrence, contradicting minimality. Put \(D=|\det H|\).
For \(0\le t\le T\), the matrices
\(A^t H=[v_t,\ldots,v_{t+s-1}]\) use only the data (2).
There is a large common divisor in the determinants for
**every square minor** of \(A^t\). Complete the selected rows
to a square matrix by appending the coordinate rows for the omitted
columns. Its determinant is the desired minor up to sign. Right
multiplication by \(H\) now gives only rows of \(A^tH\) and \(H\).
In each row the entries are proportional modulo \(P\) to
\((1,u,\ldots,u^{s-1})\). Subtract \(u^j\) times the first column
from column \(j\) for \(1\le j<s\), numbering from zero.
The determinant is divisible by \(P^{s-1}\), as is \(D\).
Hadamard's inequality before these column operations bounds
each such determinant in absolute value by
\((\sqrt{s}P/(k+1))^s\). Thus every minor of \(A^t\)
has denominator dividing the integer \(D'=D/P^{s-1}\), and
both its absolute value and \(D'\) are bounded by
\[
       B=P\big(\sqrt{s}/(k+1)\big)^s<2^{k+1-ns/2}.
\]
In particular \(1\le D'\) already forces \(s<2(k+1)/n\).

Consider the increasing lattices
\[
       \Lambda_t=\sum_{j=0}^t A^j\mathbb Z^s
                  \subset (D')^{-1}\mathbb Z^s .
\]
Each strict inclusion costs index at least two. The total
index has binary logarithm at most
\[
 s\log_2 D'<s(k+1-ns/2)\le (k+1)^2/(2n)<T.
\]
Some consecutive
lattices coincide, giving a full lattice carried into itself by
\(A\). Thus its characteristic polynomial \(f\) is integral.
Let \(M(f)=\prod_{\lambda}\max(1,|\lambda|)\) over all complex
eigenvalues with multiplicity, and let \(b\) count those of
modulus greater than one. The product of the expanding eigenvalues
raised to \(T\) is an eigenvalue of the \(b\)-th exterior power
of \(A^T\), by triangularization over the complex numbers.
Its entries are the \(b\)-rowed minors bounded above. Thus by
the maximum absolute row sum, also trivially when \(b=0\),
\[
  M(f)^T\le {s\choose b} B <2^{k+1-(n-2)s/2}.
\]
By maximizing the quadratic in \(s\),
\[
 16s\big(k+1-(n-2)s/2\big)\le 8(k+1)^2/(n-2)\le T,
 \qquad M(f)<2^{1/(16s)}.                                     \tag{3}
\]

## 3. Why the recurrence must be cyclotomic

Here is an elementary root bound for completeness. For any monic
irreducible integer polynomial of degree \(r\) with nonzero roots
\(\alpha_i\) that are not roots of unity, put
\(M=\prod_i\max(1,|\alpha_i|)\). Then
\[
                           M>2^{1/(16r)}.                    \tag{4}
\]
Choose a prime \(4r<p<8r\) by Bertrand's postulate.
The \(\alpha_i^p\) are distinct. Indeed for a root \(\alpha\),
write \(K=\mathbb Q(\alpha^p)\) and \(e=[\mathbb Q(\alpha):K]\le r\).
The norm of \(\alpha\) down to \(K\) has \(p\)-th power
\((\alpha^p)^e\). Since \((e,p)=1\), combining this norm and
\(\alpha^p\) with Bézout exponents produces a \(p\)-th root
of \(\alpha^p\) in \(K\). Any difference from \(\alpha\) by a
nontrivial root of unity would put a primitive \(p\)-th root in
a field of degree \(r<p-1\). Therefore \(e=1\).
The two sets of roots are also disjoint. Otherwise an automorphism
of the splitting field carries some root to its \(p\)-th power,
and iterating to its finite order makes that root torsion.

Let \(g,g_p\) be the monic polynomials for the two sets. Both
are integral by conjugation invariance and integrality of the
roots. They agree modulo \(p\) by Frobenius on the elementary
symmetric functions. Their nonzero resultant is divisible by
\(p^r\), since \(g_p=g+pB\) for an integer polynomial \(B\).
The absolute Vandermonde determinant on all \(2r\) roots is
therefore at least \(p^r\). The two within-set determinants
have absolute values at least one by their nonzero integral
discriminants. Bounding the rows indexed by roots by their Euclidean norms
instead gives
\[
       p^r\le (2r)^r M^{(p+1)(2r-1)}.
\]
Since \(p/(2r)>2\) and \(p+1\le8r\), this proves (4). Applying it to each irreducible
factor of \(f\) contradicts (3) unless every root is a root of
unity. Hence \(f\) is a product of cyclotomic polynomials.

## 4. The local order excludes every proper prime component

Reducing the first recurrence for \(f\) modulo \(P\) and cancelling
the unit \(u^{j_0}\) yields \(f(u)=0\bmod P\).
At any prime \(p\mid P\), some factor \(\Phi_m\) of \(f\)
therefore vanishes at \(u\bmod p\). Its order divides \(m\)
because \(\Phi_m\) divides \(X^m-1\).

If \(p\) is proper then \(P/p\) has a prime divisor at least
\(2k+1\), as 2 has order \(2k\) at every prime divisor. Thus
\(p\le P/(2k+1)<Q/(2k)=2L\).
Since \(2L\) is dyadic, \(3^{2L}\bmod p\) has odd order.
The odd exponent \(a\) makes \(2^{-a}\) have order \(2k\);
their product has order divisible by \(2k\).
This forces \(2k\mid m\) and \(\varphi(m)\ge k\),
contradicting \(\deg f<k\). This proves (1).

The obstruction concerns a whole short window at each block.
A single small lift is insufficient, and the spatial drift
\(-aj\) is essential to the prime control. Replacing tripling by
the affine Collatz branch in displacement coordinates changes
the spatial index by the known opposite rotation \(2(2Lj+t)\)
to obtain exactly the same reads.

## 5. Exact controls

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_carry_short_windows.py`.
At widths 8 and 16 the checker verifies the update against
the seam bit of the odd state on every nonzero residue. It
then checks every multiplier from the starting power one.
The numbers of permanently quiet multipliers are respectively
2 and 4, and the longest finite quiet prefixes have lengths
4 and 12. Width 8 is only a control for the window identity.

At width 16, multiplier 2 passes the first twelve blocks before
failing. The unrelated multiplier 256 stays quiet forever
because its square is \(-1\), giving a genuine cyclotomic
recurrence. The checker constructs a pigeonhole relation and
tests its integer lift for each of the four permanently quiet
multipliers. These examples explain the need for both a
bounded-recurrence argument and a separate order argument.

For the actual prescribed multiplier the checker compares the
rotated seam updates with the middle-third formula for the first
64 blocks at \(4\le n\le12\). The prime control at \(n=4\)
is quiet. For \(n=5,7,8,9,10,11,12\) the first nonzero bit has
\((j,t)=(1,0)\). At \(n=6\) it has \((1,1)\). The window
length 21 at \(n=33\) is checked arithmetically, without
evaluating that orbit.

## 6. A smaller block count using an explicit Mahler bound

**PROVED using a CITED theorem.** For \(n\ge33\) one may replace
\(T\) everywhere in (1) by
\[
  T_* = \left\lceil 4(k+1)\log 2
       \left(\frac{\log k}{\log\log k}\right)^3\right\rceil ,
\]
with natural logarithms. Thus the number of block indices is
\(O(k(n/\log n)^3)\) and each still needs just \(\ell\) updates.
The proof makes two changes.

First use the smaller ambient lattice
\[
  \Gamma=\{x\in\mathbb Z^s:x_i\equiv u^i x_0\bmod P,
                                     \ 1\le i<s\}.
\]
Every data column \(v_j\) lies there. Hence the increasing
lattices \(\sum_{j=0}^t A^jH\mathbb Z^s\), \(t\le T_*\),
lie between \(H\mathbb Z^s\) and \(\Gamma\).
The latter has index \(P^{s-1}\) in \(\mathbb Z^s\), so
the index between the endpoints is just
\(D/P^{s-1}=D'<2^{k+1}\). Since \(T_*>k+1\), stabilization
again proves integrality of \(f\).

Second, by the same exterior-power estimate,
\[
          \log M(f)<\frac{(k+1)\log 2}{T_*}
            \le \frac14\left(\frac{\log\log k}{\log k}\right)^3.
\]
For a noncyclotomic irreducible factor of degree \(16\le r\le k\),
[Voutier's theorem, Acta Arithmetica 74 (1996), p. 83](https://arxiv.org/pdf/1211.3110#page=3)
gives a strict lower bound of \(\tfrac14(\log\log r/\log r)^3\)
for its logarithmic Mahler measure. This contradicts the display
since \(\log\log x/\log x\) decreases for \(x\ge16\).
For \(r\le15\), (4) already gives a lower bound
\((\log 2)/240\), which suffices since \(\log k>20\)
and \((\log20)/20<3/20\). The same local order argument
then proves (1). This refinement leaves the prescribed power
\(3^{2L}\) unchanged.

## 7. The odd blocks at exactly the prescribed half-return

The same test works on the other half of the sampling grid, at
times \(L,3L,5L,\ldots\), and on any positive odd stride of the
block index within either half. Use the [two-term prediction](fermat-double-sign.md)
\(3^L=2^e J\) in the prime case, with \(J=1+2^{k/2}\) and
\(e=3k/4+(a-1)/2\) using an odd integer lift of \(a\).
Changing the lift can at most negate the prediction, which
does not change \(D\). In (1) use the reads
\[
          D_{-aj-e}(3^{(2j+1)L+t}),\quad 0\le t<\ell.
\]
At a prime the unrotated argument after normalization is
\(\pm 3^t J\), quiet by \(2\cdot3^\ell J<P\) for \(k\ge16\).
Indeed \(2\cdot3^\ell<3(k+1)\) and \(3(k+1)<2^{k/2}-1\)
in this range.

For block indices \(j=j_0+dv\) with \(d\) odd and positive,
the centered lifts are those of \(c(u^d)^v\), with \(c\) the
unit \(2^{-e}3^L u^{j_0}\) on odd blocks and \(u^{j_0}\)
on even blocks. Every step above uses only that the initial
factor is a unit and the multiplier has local order divisible
by \(2k\) at each proper prime divisor. Odd powering preserves
this divisibility. Thus (1) and its smaller bound in §6 still
apply. This permits testing the odd blocks alone without first
forming the normalized residue at time \(2L\).

**FINITE-EXACT.** The same checker compares both evaluations
on the first 64 odd blocks at strides 1, 3 and 5 for
\(4\le n\le12\), testing the prime and composite outcomes.
