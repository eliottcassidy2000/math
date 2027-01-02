# The weakest modes of the paired skew pencil: a parity split

Use the [paired pencil, weight assumptions and notation](https://github.com/eliottcassidy2000/math/blob/447cc4d4c8a0116862f51db240570c16312ed8a4/research/paired-euler-hankel-skew-pencil-semicircle.md). This proof combines the shift-by-one bound on the centered logarithmic derivative with a continuum limit for the inverse of an alternating path. The application to Akita's Euler characteristics is conditional as in that note.

Let $n,k\to\infty$, $k\le An$. Write $\lambda_l$ for the $l$-th **positive** eigenvalue, starting at the smallest, of $iC^{-1/2}SC^{-1/2}$. Then for each fixed $l\ge1$,
$$\sqrt{k(n+k)}\,\lambda_l=\begin{cases}
(l-1/2)\pi+o(1)&k\ \text{even},\\
l\pi+o(1)&k\ \text{odd}.
\end{cases}$$
Odd size has a zero mode, not counted. The bulk semicircle alone would not resolve this difference.

## 1. Transfer below the first nonzero mode

In the first Gram basis of the linked proof the multiplication matrix has spectrum between $c_A n$ and $C_A n$. Apply its lower bound also at shift $n-1$, to the **same polynomial** $p$ of degree below $k$ normalized at $n$. Since $y w_{n-1}=w_n$, this gives $\int(n/y+y/n)|p|^2w_n=O_A(1)$. Thus the previous split at $\sqrt n$ applies to every unit vector, and $\|B-\beta(n)I\|=O_A(\log^{-2}n)$ in operator norm. The adjacent entry approximation already has this error. To extract a strict triangle, pad to a power of two and bisect recursively: at each level the rectangles between siblings have disjoint input and output sets, costing at most the original norm. Hence
$$\|C_*-G\|\ll_A\log^{-2}n,\quad \|S_*-K\|\ll_A\log^{-1}n.$$
Both symmetric matrices are comparable to $nI$. Inverse square roots of the matrices divided by $n$ are operator Lipschitz here: integrate the resolvent difference against $t^{-1/2}dt/\pi$ over $t>0$, dominated after removing the perturbation norm by $t^{-1/2}(c_A+t)^{-2}/\pi$. Thus the normalized Hermitian matrices differ by $O_A(1/(n\log n))$, negligible on our scale by the min-max principle.

## 2. Remove the eigenvalue from the off-diagonal

Write $d_j=n+2j$, $w_j=\sqrt{j(a+j-1)}$, $a=n+O(1)$ as before. The pencil $iK-\lambda G$ has diagonal $-\lambda d_j$ and adjacent magnitudes $w_j\sqrt{1+\lambda^2}$. Diagonal phases remove the arguments on a path. Congruence by $d_j^{-1/2}$ and division by $\sqrt{1+\lambda^2}$ reduce it to the ordinary zero-diagonal path with adjacent weights
$$b_j=w_j/\sqrt{d_j d_{j-1}},\quad 1\le j<k,$$
at eigenvalue $\mu=\lambda/\sqrt{1+\lambda^2}$. This increasing change has derivative one at zero.

## 3. The inverse is integration on a nonuniform mesh

Put $r=\lfloor k/2\rfloor$. Order the even vertices first (indexing from zero), then the odd ones. Up to sign changes the off-block is a lower bidiagonal matrix $T$ with diagonal $b_{2i-1}$, subdiagonal $-b_{2i}$ (position $(i+1,i)$), $1\le i\le r$, with the last subdiagonal present only at odd size. The positive eigenvalues are exactly its singular values. For its first $r$ rows $T_0$,
$$(T_0^{-1})_{ij}=b_{2j-1}^{-1}\prod_{l=j+1}^i b_{2l-2}/b_{2l-1}\quad (i\ge j).$$
Set $h_i=1/b_{2i-1}$, $H=\sum_{i=1}^r h_i$. Uniformly, this entry equals
$$\sqrt{h_i h_j}\exp(O_A(1/j)).$$
Indeed after dividing by the square root the log is a sum of centered second differences of $\log b$ multiplied by $-1/2$. The explicit formula has second derivative $O_A(s^{-2})$ for real $s\ge1$ through $k+1$. Also $h_i\asymp_A\sqrt{n/i}$ and
$$H\sim\sqrt{k(n+k)}.$$
For the latter, replace $h_i$ by $(n+4i)/\sqrt{2i(n+2i)}$ with relative error $O_A(1/i)$. The resulting decreasing sum differs by $O_A(\sqrt n)$ from its integral over $0\le i\le r$, namely $\sqrt{2r(n+2r)}$.

Partition $[0,1]$ into consecutive cells of lengths $h_i/H$ and use normalized indicators as basis. Extend by zero on the orthogonal complement. Then $T_0^{-1}/H$ tends in Hilbert-Schmidt norm to $Vf(t)=\int_0^t f(s)\,ds$. In fact the step kernel is bounded, zero above the diagonal cells and $1+O_A(1/j)$ strictly below in column $j$. The first finitely many columns have vanishing total width, and the diagonal cells have vanishing total area because $\max h_i/H=O_A(r^{-1/2})$.

At odd size, the extra row makes the range the orthogonal complement of the unit vector $u$ with $u_{i+1}/u_i=b_{2i-1}/b_{2i}$. Extend $h$ formally by $h_{r+1}=1/b_{2r+1}$ using the same analytic expression. The ratios $u_i/\sqrt{h_i}$ differ from the final ratio by factors $\exp(O_A(1/i))$, by the same second-difference sum. Thus $u$ differs in norm by $o(1)$ from $(\sqrt{h_i/H})_{i\le r}$ extended by a final zero (the last mass is $O_A(1/r)$; split off finitely many initial cells as above). The pseudoinverse is exactly $T_0^{-1}[I_r\ 0](I-uu^T)$. After division by $H$, its limiting operator is therefore $V$ with the input projected off the constants, the extra column negligible in norm.

Finally the singular values of $V$ are $1/((l-1/2)\pi)$: the kernel of $VV^*$ is $\min(s,t)$, inverse to $-d^2/dt^2$ with Dirichlet condition at zero and Neumann at one. Removing the constant input replaces the kernel by $\min(s,t)-st$, Dirichlet at both ends, giving $1/(l\pi)$. These follow by differentiating the integral equations twice. Operator norm convergence gives each fixed singular value. Inverting proves the two laws, with the odd null eigenvalue protected by skew symmetry.

**Numerical check, not a premise.** With $a=n=2000$, the first three positive eigenvalues in units $\pi/(2\sqrt{k(n+k)})$ were $(0.99994,2.99982,4.99970)$ for $k=2000$ and $(1.99988,3.99976,5.99965)$ for $k=2001$, from the real tridiagonal reduction. Arbitrary interior deletions need not impose either of these two endpoint conditions.
