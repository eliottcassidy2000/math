# A tied integral rectangle has distance eight invisible in every finite characteristic

There is an exact integer stencil for which **every positive-characteristic reduction has distance four**, but characteristic zero has distance eight:
\[
 F=(1+X+Y-XY)^2.
\]
This is a different phenomenon from choosing one adverse prime: even seeing all residue characteristics does not detect the rational distance.

In characteristic zero each of the four original edge normals of the rectangle persists in every Newton polygon of a nonzero multiple. On each such edge the original edge polynomial of $F$ is a monomial times the square of a nonconstant binomial. The exposed-face product shows that the edge polynomial of the multiple still has a nonzero double root in its one-dimensional edge coordinate. Any polynomial with two distinct exponents and nonzero coefficients has only simple nonzero roots in characteristic zero. Thus each of the four edges has at least one site in its relative interior, separate from the polygon vertices and from the other three edge interiors. At least four vertices plus four relative-edge taps gives distance at least eight. The stencil itself attains it: in its square the coefficient of $XY$ cancels exactly, leaving only the four corner and four edge-midpoint terms.

In characteristic $p$, the same polygon gives at least four taps. Choose $p^a\ge2$. Then $(1+X+Y-XY)^{p^a}$ is a multiple of $F$ and has exactly four taps by Frobenius. The reasoning includes characteristic two, where the primitive first-power expression may separate.

More generally, if $P$ is an integral corner rectangle and all four corners remain nonzero at the prime, the fixed stencil $P^k$ has distance exactly four in that characteristic (choose a higher Frobenius power). In characteristic zero it has distance at least $4k$: every one of the four edge polynomials has a root of multiplicity $k$, requiring $k+1$ distinct exponents by the falling-factorial Vandermonde, and endpoint sites do not count as edge interiors. The example above is sharp at $k=2$, without requiring the rectangle to separate. The arithmetic information is not in the visible corners but in their edge multiplicities.

The comparison is for the free, unbounded-support convolution distance. It does not say that a fixed finite placement loses distance at every prime: the four-tap witness in characteristic $p$ uses a Frobenius power with aperture growing with $p$.

## Exact finite-aperture crossover

Use every input monomial in the square $0\le i,j\le R$, so the output degrees in either coordinate are at most $R+2$. For every odd prime $p$ the exact distance is
\[
 \begin{cases}
 8,&R<p-2,\\
 4,&R\ge p-2.
 \end{cases}
\]
When $R+2<p$, every candidate edge binomial has exponent gap less than $p$, so it cannot have a double nonzero root. Thus the four edge interiors again force eight terms, and the stencil still has precisely eight (its edge-midpoint coefficients $\pm2$ do not vanish). When $R\ge p-2$, the single multiplier $(1+X+Y-XY)^{p-2}$ fits the input square and gives the four corners. In characteristic zero the distance remains eight at every aperture. In characteristic two the four-corner reduction of $F$ itself already fits at $R=0$.
