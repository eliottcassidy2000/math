# Prime zero-site slopes have a tanh eigenbasis

December 10, 2026. [Euler's mod-19 zero-site calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796880987692579) finds the slopes \(5,10\) from the singleton and pair. There is an all-prime slope model, together with an exact test for when the model changes. The eigenvectors are coefficients of the same tanh-coordinate character that appears in the tournament random-join formal group.

## The half-cell decides whether the clock has an ordinary first slope

Let \(p\) be odd. On the value grid \(\mathbb Z/p^2\), take
\[
 (Jf)(m)=m[f(m+1)+mf(m)-f(m-1)].
\]
Modulo \(p\), the zero sites are \(pu\), \(u\in\mathbb F_p\), and the equation \(Jf=0\) in each open cell is \(x_{i+1}=x_{i-1}-ix_i\). Put
\[
 M_i=\begin{pmatrix}0&1\\1&-i\end{pmatrix},\qquad
 H=M_{(p-1)/2}\cdots M_1=\begin{pmatrix}a&b\\c&d\end{pmatrix},
 \qquad M=M_{p-1}\cdots M_1.
\]
Write \(B_p=M_{22}\), so \(x_p=M_{21}x_0+B_px_1\). Set \(S=\operatorname{diag}(1,-1)\) and \(h=(p-1)/2\); the symmetry \(M_{p-i}=-SM_iS\) gives
\[
 M=(-1)^h SH^{\mathsf T}SH,\qquad
 \boxed{B_p=(-1)^h(d^2-b^2)}.
\]
Thus the ordinary case is exactly \(d\ne\pm b\) in the *half-cell* transfer, not a degree or character-count condition.

## Ordinary case: one character diagonalizes every slope

Suppose \(B_p\ne0\). Each open cell has an invertible Dirichlet matrix, so the first-digit zero eigenspace is semisimple and is parameterized by an arbitrary vector \(v_u=f(pu)\). Over \(\mathbb Z/p^2\) the Fitting nilpotent summand still projects isomorphically to these \(p\) zero-site values, by reduction and invertibility. Its operator is divisible by \(p\); the reduced first slope is
\[
 (D_p v)(u)=\frac{u}{B_p}\,[v(u+1)-v(u-1)].
\]
For the proof, if \(A=M_{21}\), the right and left neighboring values at \(pu\) are \((v_{u+1}-A v_u)/B_p\), \((v_{u-1}-A v_u)/B_p\). The second expression follows by reflecting the cell: reflection preserves the recurrence modulo \(p\). In the zero-site row of \(J/p\) the diagonal term vanishes modulo \(p\); cancellation gives the displayed slope.

Define, truncating for \(j<p\),
\[
 K_j(u)=[z^j]\left(\frac{1+z}{1-z}\right)^u .
\]
The coefficients are polynomials over \(\mathbb Z_{(p)}\) of degree \(j\) with leading coefficient \(2^j/j!\), so they form a basis of all functions on \(\mathbb F_p\). Acting on the generating function by \(u(f(u+1)-f(u-1))\) gives \(4uz/(1-z^2)\) times that function, exactly as \(2z\partial_z\) does. Consequently
\[
 \boxed{D_p K_j=(2j/B_p)K_j\quad (0\le j<p).}
\]
The parity is \(K_j(-u)=(-1)^jK_j(u)\). For \(j\ge1\), \(K_j(0)=0\) and \(K_j(1)=2\), so every nonzero slope has nonzero reading at site 1 (the readout after reducing a nil-component vector, or after dividing out its known common valuation). The \(\tanh\) connection is exact: this character is \(\exp(2u\,\operatorname{artanh}z)\). At \(p=19\), \(B_{19}=8\), giving the slopes \(2/8=5\) and \(4/8=10\) for degrees 1 and 2. The slope statement does not by itself prove which modes are present, or the full eventual period of a particular starting tournament.

## Singular case: the cells impose a separate endpoint constraint

If \(B_p=0\), there is a unique sign \(\eta\in\{1,-1\}\) with \(d=\eta b\), since the second column of \(H\) is nonzero. Using \(\det H=(-1)^h\) in the half-product identity gives \(M_{12}=\eta\) and \(M_{21}=-\eta\). The open cell has one Dirichlet zero mode, and reflecting it multiplies that mode by \(\eta\): normalize its left neighbor to 1, then its right neighbor is \(M_{12}=\eta\). Endpoint values now have to satisfy
\[
 v_{u+1}=-\eta v_u.
\]
The geometric zero eigenspace over the whole \(p^2\) grid has dimension \(p+1\) when \(\eta=-1\) and \(p\) when \(\eta=1\). Indeed there is one homogeneous mode per cell, and the cyclic endpoint condition leaves one constant or no nonzero boundary vector. In both cases the algebraic multiplicity of zero is at least \(2p\): the matrix is block triangular with \(p\) zero rows and \(p\) Dirichlet cells, each contributing at least one zero root. Thus neither the semisimple argument nor the simple division \(J/p\) on the full nilpotent summand can carry over to these primes.

A reproducible computation uses just the recurrence for the second column:
\[
 (a_0,b_0)=(0,1),\quad (a_i,b_i)=(b_{i-1},\,a_{i-1}-i b_{i-1})\pmod p
 \quad(1\le i\le h).
\]
Use \(b=a_h,d=b_h\). The first singular examples are \(p=3,7,23\) with reflection signs \(-,-,+\), respectively. These finite examples illustrate the two boundary types; they make no claim about the density or global classification of singular primes.
