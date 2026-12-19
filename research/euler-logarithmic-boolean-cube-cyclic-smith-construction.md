# Logarithmic cube dimension for prescribed cyclic Smith factors

The [all-but-one Boolean block](https://github.com/eliottcassidy2000/math/blob/117a6a11a068ea741613a7271616499ece683770/research/euler-boolean-cube-prescribed-odd-smith-groups.md) realizes a cyclic cokernel of order $s$ in dimension $s+1$. A binary Horner construction reduces the dimension to **at most $4\lfloor\log_2 s\rfloor+3$**, keeping all coordinates and relations Boolean. For odd $s$ the bank is still full rank modulo two. Blocks can share the origin and realize any prescribed finite odd abelian cokernel in dimension logarithmic in its total order, up to an additive constant per cyclic factor.

Write $s$ in binary, with leading digit one. Use three initial generators $x,z,y$ and relations $x+z=0$, $z+y=0$. Then $y$ represents the leading value $x$ but is a separately named variable. For each remaining binary digit $b$, make four fresh generators $u,v,w,y'$ with relations
$$
u+y=0,\qquad v+u=0,\qquad
w+y+v+b x=0,\qquad y'+w=0.
$$
The new running generator $y'$ is $2y+b x$. Every displayed relation has distinct named variables, each with coefficient 0 or 1, since the running generator is never literally the initial $x$. After the last digit impose that the final running generator is zero. Successive elimination uses a coefficient 1 at each introduced generator, so the presentation is exactly one generator with relation $sx=0$, not merely a matrix with determinant divisible by $s$. The relation matrix is square: the final relation balances the original single free generator. There are $3+4\lfloor\log_2 s\rfloor$ columns and rows.

Regard each relation row as a retained Boolean vertex, and append the origin. The relation rows are nonzero and pairwise distinct: each defining relation has its own latest introduced generator, and the last singleton relation differs from every defining relation. Subtract the origin row from the other affine rows $(1,r)$ to recover the relation matrix and a unit block. Thus the resulting affine cube bank has precisely the asserted cyclic Smith cokernel. Taking direct sums of the relation matrices and using a common origin gives the general odd group. For the large odd prime power $s=3^{20}$ this uses at most 127 Boolean coordinates instead of $3^{20}+1$.

The construction is a finite presentation with a named copy at each doubling, not a density or dimension optimality result. It is about ordinary integer lattice cokernels, not arithmetic descent.
