# The cap-three Walsh dictionary has exactly five types in every dimension

Extend Euler's 47-site margin dictionary on eight labels. On $V=\mathbb F_2^d$, $d\ge3$, write $q=2^d$. Let integer counts $w$ have total $qh-1$ and all seven (or $q-1$) nonconstant Walsh coefficients of magnitude at most 3. For $h\ge2$ the exact number of labeled margins is
\[
 q^2\left(1+{d\brack2}_2\right).
\]
Up to affine relabeling there are **five types**, in every dimension. At $q=8$ the count is 512; at $q=16$ it is 9,216. The higher-dimensional divisibility rules do not spawn new types in this regime.

## Centering reduces to a tiny integral Fourier mass

Write $w=h+\delta$. Put $c=\bigoplus_{\delta(x)\text{ odd}}x$. For each dual label $f$, the residue of $\widehat\delta(f)$ modulo 4 is $-1-2f(c)$, by separating the two half-space sums. Translate by $c$. The nontrivial coefficients, which are all odd, are now $-1$ or $3$. Let $S$ be the set of nonzero normals with coefficient $3$. Then
\[
 \delta=-\mathbf1_{\{0\}}+g,\qquad g=\frac4q\,\widehat{\mathbf1_S}.
\]
Here $g$ is integer, $g(0)=4|S|/q$, $\sum g=0$ (zero is not in $S$), and by Parseval $\sum_x g(x)^2=4g(0)$. Thus $|S|$ is one of $0,q/4,q/2,3q/4$ and the entire square budget is at most 12.

## The five forms

1. **Empty.** $S=\varnothing$.
2. **Quarter.** $|S|=q/4$. Then $g(0)=1$ and its square mass is four, so it has four coefficients $\pm1$ with two of each sign. Since $4\mathbf1_S=\widehat g$, the four signed characters have sum 0 or 4, hence product $+1$ identically. Their four positions have XOR zero, forming a 2-plane containing 0. The two nontrivial sign equations cutting out $S$ say exactly that $S$ is a coset of a codimension-two subspace not containing zero. Conversely all such cosets work.
3. **Half, linear.** $|S|=q/2$. Now $g(0)=2$ and the remaining square mass is four. If it is one coefficient, it must be $-2$, hence $S$ is the outside half of a linear hyperplane.
4. **Half, quadratic.** Otherwise the remaining mass consists of four coefficients $\pm1$, one positive and three negative because their sum is $-2$. The four signed characters have sum $\pm2$, hence product $-1$ identically. Their positions form an affine 2-plane *not* containing zero. Conversely any such four positions with exactly one marked positive sign work: their product is $-1$ and therefore adjoining the constant $2$ gives only $0,4$. This is the quadratic half type, and all choices are linearly equivalent.
5. **Three quarters.** Take the complement $T$ of $S$, now with $|T|=q/4$ and $0\in T$. The corresponding $g_T=(4/q)\widehat{\mathbf1_T}$ has four nonzero coefficients all $+1$, since its square mass and its sum are both four. The same product argument makes their positions a 2-plane through zero. Thus $T$ is a linear codimension-two subspace.

These forms all give nonnegative $w$ if $h\ge2$. The center is unique: the Fourier residues determine $f(c)$ for every $f$, and hence $c$ itself.

For fixed center, the five type counts are respectively
\[
 1,\quad 3{d\brack2}_2,\quad q-1,\quad
 4(q/4-1){d\brack2}_2,\quad {d\brack2}_2 .
\]
The fourth counts a 2-plane not through zero and one of its four positive positions. Summing gives $q(1+{d\brack2}_2)$, multiplied by $q$ choices of center. These are exact margin constraints, not a claim that each type extends to a multidimensional blocker.
