# A reversible integer clock with a tetrahedral entropy limit

The two-neighbor XOR clock acts on a finite binary board. Its physical mask at a sampled time has a natural integral lift with *one* signed inverse and a different long-time behavior. On a circle of $n=q^2+1$ sites, $q$ even, take the integer convolution
$$
           U(X)=X^{1-q}(1+X^2+\cdots+X^{2q-2}).
$$
When $q=2^m$ its binary reduction equals $(X+X^{-1})^{q-1}$, since each binomial coefficient in that row is odd. Thus this is a lift of the marked uniform stencil. Applying the nearest-neighbor *integer* sum $q-1$ times instead gives different integer coefficients. [The precise binary stroboscope](RULE90-CLOCK.md)

**PROVED.** On the integer lattice of zero-sum positions, the inverse of $U(X)$ is $-U(X^q)$. The induced real torus automorphism is hyperbolic, with exactly $q^2/2$ expanding and $q^2/2$ contracting real dimensions. Its determinant is one. For $q=8$ this is a 64-dimensional hyperbolic toral automorphism even though its binary reduction has only periods 1, 3 and 9.

Indeed there is an integral identity in $\mathbb Z[X]/(X^n-1)$,
$$
             U(X)U(X^q)=(1+X+\cdots+X^{n-1})-1 .
$$
The two factors place a pair of $q$-ary digits in positions $i+qj$. Their exponent is $1-q^2+2(i+qj)$, hence $2,4,\ldots,2q^2\bmod n$, precisely the nonzero residues. The all-ones convolution vanishes on zero-sum words. On a nontrivial spectral root $x$ the multiplier is the real number $(x^q-x^{-q})/(x-x^{-1})$. It cannot have absolute value one: the equality of the squared sines would give $x^q\in\{x,x^{-1},-x,-x^{-1}\}$. The negative possibilities have even order, and the positive ones require the order to divide $\gcd(q^2+1,q\pm1)=1$. The four-element orbits of $x\mapsto x^q$ have eigenvalues $z,-1/z,z,-1/z$; no nontrivial root is fixed by squaring this map, since that acts by inversion. Each quartet has product one and two expanding directions. The odd-function sector $f(-i)=-f(i)$, $f(0)=0$, retains one of each opposite spatial root pair and is itself hyperbolic.

**PROVED with the classical entropy formula for toral automorphisms.** Writing $h(q)$ for the topological entropy on this torus, the entropy per board coordinate is
$$
             \lim_{q\to\infty,\ 2\mid q}\frac{h(q)}{q^2}
                 = m(1+X+Y+Z)=\frac{7\zeta(3)}{2\pi^2}.
$$
Here $m$ is logarithmic Mahler measure. The four monomials are the four vertices of the standard three-dimensional simplex. The integral clock thus supplies a dimension-three simplex polynomial from the two marked difference axes in its inverse identity. The value of that Mahler measure is Smyth's classical evaluation. [Smyth on explicit Mahler measures](https://www.maths.ed.ac.uk/~chris/preprints/smythJTNB.pdf)

For a toral automorphism the entropy is the sum of $\log^+|z|$ over the eigenvalues with multiplicity. Here it is the sum over $1\le k<n$ of
$$
        \left(\log|\sin(2\pi qk/n)|-\log|\sin(2\pi k/n)|\right)_+ .
$$
The pairs $(k/n,qk/n)$ are uniformly distributed in the two-torus in the limit. For a fixed nonzero integer frequency $(a,b)$ the grid character sum over all $0\le k<n$ vanishes once $n\nmid a+bq$, which holds for all sufficiently large $q$. The excluded zero grid point has negligible weight for bounded tests. Truncating the logarithms from below gives such continuous tests. Truncation also works in mean uniformly asymptotically: each marginal permutes the uniform nonzero grid, and the aggregate of $|\log|\sin||$ within distance $\epsilon$ of a zero is $O(\epsilon(1+|\log\epsilon|)+(\log n)/n)$ after normalization, by comparison with the decreasing logarithm integral.

With $U,V$ independent uniform on $[0,L]$, $L=\pi/2$, the limit is $L^{-2}\int_0^L(2t-L)\log(\sin t)\,dt$. The cosine series of $\log(\sin t)$ gives the odd reciprocal cubes, so the integral is $7\zeta(3)/8$. One may first damp the series by $r^k$ and then take $r\uparrow1$ in the integral. Dividing by $L^2$ gives the displayed constant. To identify the polynomial directly, group $1+X+Y+Z=(1+X)+Y(1+Z/Y)$. On the three-torus the coordinates $X,Y,Z/Y$ are independent. Jensen's formula in $Y$ yields the logarithm of the larger of $|1+X|$ and $|1+Z/Y|$. Each single logarithm has mean zero and has the law of $\log(2\sin U)$, giving exactly the same expectation.

The entropy is a real torus invariant of the explicitly lifted operator. The primality criterion is a normal-play statement about its binary reduction. The signed inverse above specifies the shared operator on which both statements can be tested.
