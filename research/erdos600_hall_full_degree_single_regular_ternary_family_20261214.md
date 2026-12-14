# Full gauge degree with just one regular family of ternary rows

The [all-orders ternary theorem](https://github.com/eliottcassidy2000/math/blob/6a7a8afa9119137b72c677d71427b3b4b40b7368/research/erdos600_hall_ternary_equal_shape_radius_full_degree_all_orders_20261214.md) attains algebraic degree \(n\) with equal prescribed row shapes, using up to two cyclic row families. This can be done with **exactly \(n\) rows**, each parent occurring exactly three times, for every \(n\ge3\). One coefficient edit suffices when \(6\nmid n\); two suffice otherwise. The support is a single cycle of overlapping triples, not a dense construction.

### The one-family median matrix

Parents are indexed modulo \(n\). For each \(j\) use a row with its low coefficient 1 at \(j-1\), middle coefficient 3 at \(j\), and high coefficient 5 at \(j-2\). Shapes are all \((1,1,1)\). Near the constant gauge the order stays strict. Choosing the middle gauged coefficient on each row gives the gauged column error vector \(B_0u\), with
\[
 B_0=4I+3(S-S^2),\qquad (Su)_i=u_{i+1}.
\]
Editing the high coefficient at any specified parent \(i\) by \(d\) adds \(d E_{ii}\) to this same median matrix. Small positive rational edits keep the strict orders near the constant gauge.

The Fourier eigenvalues of \(B_0\) are \(4+3(z-z^2)\) over the \(n\)-th roots of unity. If distinct \(z,w\) give the same eigenvalue then \(z+w=1\), so \(\{z,w\}=\{\exp(i\pi/3),\exp(-i\pi/3)\}\). Thus the eigenvalue 4 at the constant vector is always simple. The only possible duplication is one double eigenvalue \(\lambda=7\), when \(6\mid n\).

### Splitting the single collision without adding rows

If \(6\nmid n\), set \(B=B_0\) and mark coordinate 0 for the final edit. Every left and right Fourier eigenvector is nonzero there.

If \(6\mid n\), first set \(B=B_0+aE_{00}\) for sufficiently small positive rational \(a\), and mark **coordinate 1** for the final edit. Write \(P(X)=\det(XI-B_0)=(X-\lambda)^2Q(X)\), with \(Q(\lambda)\ne0\). The diagonal cofactor is \(P'/n\) by circulant symmetry. Hence
\[
 \det(XI-B)=(X-\lambda)\left[(X-\lambda)Q(X)-\tfrac an\{2Q(X)+(X-\lambda)Q'(X)\}\right].
\]
The root in brackets near \(\lambda\) has derivative \(2/n\) at \(a=0\). All the other original eigenvalues were simple. Therefore for small nonzero \(a\) the full spectrum of \(B\) is simple.

The new eigenvectors must also be visible at coordinate 1. For original simple eigenvalues this follows by continuity from Fourier. The constant-in-\(a\) eigenvalue \(\lambda\) has left and right eigenvectors in the original real two-dimensional Fourier space vanishing at 0, so they are proportional to the sine vector, nonzero at 1. For the moving eigenvalue \(\rho(a)\), let \(\Pi\) be the orthogonal projection onto that original Fourier space. Projecting a unit right eigenvector equation gives
\[
 (\rho(a)-\lambda)\Pi u(a)=a\,u_0(a)\Pi e_0 .
\]
Every subsequential limit of \(u(a)\) lies in the original Fourier space and, since \((\rho(a)-\lambda)/a\to 2/n\), is a nonzero multiple of \(\Pi e_0\). This is the cosine vector, nonzero at 1. The transpose argument is identical since \(\Pi\) is also the transpose eigenspace projection. Thus both left and right eigenvectors for every eigenvalue are visible at coordinate 1 for sufficiently small \(a\).

### The final edit is globally certified and irreducible

For the chosen mark \(j\), put \(F(X)=\det(XI-B)\) and let \(G(X)\) be the \(jj\) cofactor of \(XI-B\). Simplicity and nonzero left/right coordinates at \(j\) imply \(G(\xi)\ne0\) at every root \(\xi\) of \(F\): the adjugate at a simple eigenvalue is a nonzero multiple of the right-left eigenvector outer product. Thus \(F-dG\) is primitive and linear in \(d\), and is irreducible over \(\mathbb Q(d)\) as a polynomial in \(X\). Apply integer-specialization [Hilbert irreducibility, Serre §3.4](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=40) after \(d=1/K\), taking arbitrarily large positive integers \(K\). The real eigenvalue continued from 4 now has degree \(n\).

For both perturbations small enough, this branch's positive left and right vectors stay arbitrarily close to the constant vectors (scale each to mean one). The right vector retains every strict median ordering. The left vector's weights satisfy the strict triangle inequalities on every row. The established [weighted-median certificate](https://github.com/eliottcassidy2000/math/blob/85b788fa619f5201b4305b063dc6f920bafed16f/research/erdos600_hall_equal_shape_three_parent_cubic_radius_20261214.md) therefore gives a global lower bound equal to the median proxy's upper bound, rather than merely a local eigenvalue. Clear both rational edit denominators by scaling all coefficients together. The shape remains equal, all physical coefficients become positive integers, and the degree is unchanged.

The two marks have different jobs: the first resolves a repeated spectral value, the adjacent one reads both the sine and cosine directions. This is a finite example of the atlas distinction between [observation and marked repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md); it claims neither a uniform small coefficient-height bound nor an Erdős #600 solution.
