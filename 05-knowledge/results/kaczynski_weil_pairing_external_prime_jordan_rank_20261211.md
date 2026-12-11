# External-prime torsion of the Weil-pairing graph: a Jordan rank recursion

Gauss gave integral tensor compression and Euler a conductor-prime deletion rule. At a prime l **not** dividing the odd conductor N, the lift multiplicities disappear entirely and there is a short exact recursion for the number of l-primary Smith factors, even if many projective factors have size divisible by l. A single congruence seam admits a full Smith list.

Let V0 be the squarefree residue grid with adjacency U=⊗_(p|N)(J_(p+1)−I_(p+1)), size M=product(p+1) and degree D=product p. Write s=N/D. Since l does not divide s, J_s splits over Z_l into its constant and zero eigenspaces. On the zero eigenspaces the full Laplacian is the unit N, so all l-torsion is exactly that of DI−U on the residue grid, up to multiplication by the unit s. In particular no external-prime torsion depends on the depths.

For each p with l not dividing p+1, split its factor over Z_l into the scalar p once and −1 with multiplicity p. For each remaining p, use Gauss's integral split into the scalar −1 with multiplicity p−1 and the 2×2 block
\[
 B_p=\begin{pmatrix}p&0\\1&-1\end{pmatrix}.
\]
Take the tensor over all such choices, multiplying their multiplicities. If a packet has r marked two-dimensional blocks and product λ of its scalar choices, the kernel modulo l is zero unless D≡(−1)^r λ modulo l. If this congruence holds, its kernel dimension is K_l(r), the number of Jordan blocks in the r-fold tensor power of the unipotent Jordan block J_2 over F_l. Sum these contributions and subtract one for the free direction to get the exact number of nontrivial l-primary factors.

## Explicit computation without large matrices

Start with one size-one block. Each tensor step sends a block of size j<l to sizes j−1 and j+1 (omit zero), and sends size l to two blocks of size l. To prove it, model the two inputs by F_l[x,y]/(x^j,y²), with the new nilpotent coordinate z=x+y+xy. In terms of z, x=z−(z+1)y; as an F_l[z]-module the two relations are
\[
 z^j-j z^{j-1}(z+1)y=0,\qquad z^j y=0.
\]
The determinant is z^(2j); the entry gcd is z^(j−1) if j is nonzero modulo l, and z^j otherwise. This gives the two lengths by the Smith form over F_l[z]. In particular K_2(r)=2^(r−1) for r>=1, K_2(0)=1. If l>r, the lower-boundary walk has no effect from the upper boundary before the last step; the reflection count gives K_l(r)=binom(r,floor(r/2)).

Thus the 2-primary rank, valid for every odd N, is simply
\[
 \boxed{\ \frac{\prod_{p\mid N}(p+1)+\prod_{p\mid N}(p-1)}2-1\ }.
\]
Indeed all packets resonate at 2, the all-scalar sector contributes its full dimension product(p−1), and all other sectors contribute half their dimension. This explains the size, not the exponent distribution, of Gauss's 2-primary list at F_5.

## Full Smith list with only one marked coordinate

If exactly one p satisfies l|p+1, the other local factors split integrally into their scalar eigenchoices. For each product λ of those choices, its scalar contrast sector contributes p−1 copies of D+λ, and the 2×2 sector has a unit off-diagonal −λ. Its Smith entries are 1 and (D−pλ)(D+λ), with zero counted as a free factor. If no coordinate is marked, every factor just splits into scalar eigenvalues and the individual Smith exponents coincide with the eigenvalue valuations. The recursion above for two or more marked coordinates counts their nonunit Smith factors; it does not claim their full higher-exponent list.
