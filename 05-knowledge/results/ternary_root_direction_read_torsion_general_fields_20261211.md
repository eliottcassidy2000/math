# Root-direction read lattices: characteristic-uniform denominator bound and exact tetrahedral rank

Let \(q=p^f\) and let \(V=\{x\in\mathbb F_q^N:\sum_i x_i=0\}\). Put a row on every affine line in each direction \(\langle e_i-e_j\rangle\). Their integer span \(L\subset\mathbb Z^V\) is the comparison lattice. For a four-port system these are precisely the six pair-read directions; the [ternary shared-face calculation](https://github.com/eliottcassidy2000/math/commit/658607ffbe6d9f0115b4a6ee666c56f668bd892b) begins with this lattice at \(N=4,q=3\).

1. For every \(q\) and \(N\ge3\), the torsion of \(\mathbb Z^V/L\) is killed by \(q^{N-2}\). The free rank is \(\prod_{i=1}^{N-1}(q-i)\) if \(q\ge N\), and zero otherwise.
2. For a tetrahedron over any **odd prime** \(p\), the number of nonunit torsion factors is exactly \(4p-8\), each of order \(p\) or \(p^2\). The unit Smith count is \(6p^2-15p+14\). The calculation establishes these two counts exactly without choosing primes or testing particular \(p\).

## Graphical inclusion–exclusion controls the largest denominator

Use the group ring and write \(N_W=\sum_{v\in W}[v]\) for the norm of a linear subspace. The rational operator \(N_W/q^{\dim W}\) projects onto additive characters vanishing on \(W\). Products of these projectors correspond to taking sums of subspaces. Hence the projection \(\Pi\) onto the rational span of the read rows is the union of the line projectors, via inclusion–exclusion. If \(a\in L_{\mathbb Q}\cap\mathbb Z^V\), then \(\Pi a=a\).

The characters may be labeled by \(N\) dual coordinates up to a common translation (use the trace pairing). A direction is missed by a character unless the associated two dual coordinates coincide. Characters *outside* the read span are precisely the ordered distinct-color words modulo a common translation. This gives the free rank.

For each inclusion–exclusion term of rank at most \(N-2\), multiplication by \(q^{N-2}\) leaves an integral multiple of \(N_W\), which multiplies any integer vector into \(L\) since \(W\) contains a line direction. At full rank \(N-1\), the combined coefficient is, up to sign, \((N-1)!\): a set of directions has rank \(N-\#\text{components}\) in its edge graph, and inclusion–exclusion for proper colorings gives the polynomial \(t(t-1)\cdots(t-N+1)\). Its coefficient at \(t^1\) sums the connected spanning edge sets. The only denominator left is therefore the \(1/q\) in the full-space contribution.

If \(q<N\), the factorial is divisible by \(q\) (as \(N-1\ge q\)). If \(q\ge N\), choose one distinct-color dual word. All nontrivial trace characters of its \(\mathbb F_q\)-linear evaluation vanish on \(a\), since scalar multiples of a distinct-color word stay distinct. Thus the integral pushforward of \(a\) along that evaluation is a constant vector on \(\mathbb F_q\), and its augmentation is divisible by \(q\). In either case the full-space contribution is an integer multiple of \(N_V\), also in \(L\). Hence \(q^{N-2}a\in L\).

## The mod-\(p\) lattice dimension for four ports

Identify the modular group ring with
\(\mathbb F_p[x,y,z]/(x^p,y^p,z^p)\) by using \((1+x),(1+y),(1+z)\) for the three independent translations relative to the fourth port. A root-line norm is \((g-1)^{p-1}\). For a direction between two of the first three ports, \(g\) is their ratio, so after removing a unit the generator is \((x-y)^{p-1}\), and likewise for the other pairs. The three directions to the fourth port give \(x^{p-1},y^{p-1},z^{p-1}\).

Work in the truncated ring with exponents \(0,\dots,m=p-2\). The remaining pair generators are \(H_{xy}=\sum_{i+j=p-1}x^iy^j\) and its two counterparts. Because \((x-y)H_{xy}=0\) in the truncated ring, the entire \(xy\) family is spanned by \(x^a z^b H_{xy}\) for \(0\le a\le p-3,\ 0\le b\le p-2\). Each of these is the all-ones slice with third exponent \(b\) and total degree \(p-1+a+b\); similarly for the other two families.

Use deficit coordinates \(u,v,w\in[0,m]\) obtained by subtracting each exponent from \(m\). At fixed total deficit \(D\), a linear relation among the slices is a triple of side functions \(f_i\), zero on levels that are not active, satisfying \(f_1(u)+f_2(v)+f_3(w)=0\) whenever \(u+v+w=D\). Side \(w\) is active when \(0\le D-w\le m-1\). Relevant degrees have \(0\le D\le2m-1\).

For \(D=0\) there are three copies of one cell, giving two relations. For \(1\le D<m\) all side levels are active in an ordinary simplex. Compare neighboring cells transferring one unit between two coordinates: the first differences on all three sides must be constant with the same slope. Indeed compare all pairs of increment levels whose sum is \(D-1\) or \(D-2\); the two sums connect consecutive differences. At \(D=1\) the sole increment on each side agrees by the first sum. Thus the three side functions are affine with common slope and one relation on the constants, giving three dimensions.

For \(m\le D\le2m-1\), all levels \(0,\ldots,m\) occur. The same increment comparisons are allowed at level sums \(m-1,m-2\) (for \(m=1\) only the first is needed). To see this, the remaining coordinate is \(D-1\) minus that sum, always in \([0,m]\). So the functions are again affine with common slope. At \(D=m\) the zero level is inactive and forces each constant to vanish; the sum equation then forces slope times \(m\) to vanish, hence the slope is zero in \(\mathbb F_p\). For \(D>m\), levels zero and one are both inactive, again forcing zero. Thus these degrees have no relations.

There are \(3(p-1)(p-2)\) slice rows with total relation dimension \(2+3(p-3)\). Subtracting the resulting rank from the truncated-ring dimension \((p-1)^3\) gives modular cokernel dimension \(p^3-6p^2+15p-14\). The rational free rank is \((p-1)(p-2)(p-3)\), including zero at \(p=3\). Their difference is \(4p-8\), proving the nonunit count. Determining its split into the \(p\) and \(p^2\) factors uniformly is a finer question.
