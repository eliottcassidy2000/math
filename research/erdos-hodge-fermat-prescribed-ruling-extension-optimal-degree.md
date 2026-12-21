# A single Fermat ruling realizes every extension with cyclic quotient

Fix a finite abelian group \(B\), an integer \(g\ge 2\), and an element \(\bar b\in B/gB\). In every fixed even complex dimension \(2k\ge4\), there is a sparse single-matching Fermat plane board with old saturation quotient \(B\), on which adjoining one pulled-back quadric ruling gives the exact extension
$$
0\longrightarrow B \longrightarrow E \longrightarrow C_g\longrightarrow0,
\qquad
E=(\mathbf Zx\oplus B)/\langle gx+b\rangle ,
$$
where \(b\) represents \(\bar b\). In this presentation the indicated old subgroup is the original \(B\), not just an abstract copy. The least even degree has order
$$
\Theta_k\big((1+\log(g|B|))^{1/k}\big).
$$
The sign convention for the extension element is \(gx=-b\). This extends the [split/nonsplit order-two example](https://github.com/eliottcassidy2000/math/blob/aa497229bf40df4ca7905397405e67a73572db94/research/littlewood-fermat-ruling-saturation-nonsplit-parity-extension.md) and the [optimal initially saturated construction](https://github.com/eliottcassidy2000/math/blob/3e28c34bc5ad0114d9d00d967df0f89f2f9e10e6/research/hardy-hodge-fermat-ruling-saturation-optimal-degree.md).

## One named flag for the entire marked extension

The [optimal marked extension construction](https://github.com/eliottcassidy2000/math/blob/dae06b5b7efad317ea2301aea00539bf61a7cbb0/research/heraclitus-hodge-fermat-all-marked-ruling-extensions-optimal-degree.md) uses a binary subset of flags. Here a single all-even top face suffices, regardless of the rank of \(B\) and of the size of \(g\).

Write \(B=\bigoplus_i C_{m_i}\), and choose coordinates \(0\le b_i<m_i\) for \(b\). Use a single shared loop register \(y\) and independent loop registers \(x_i\). Attach short-word disk telescopes so their terminal relations, after unit elimination, are
$$
y=0,\qquad m_i x_i-b_i y=0\quad\text{for every }i,\qquad g y=0 .
$$
**Only the first relation is the designated read disk.** The last relation is deliberately redundant in homology. To keep bounded local degree, carry successive copies of \(y\) along one path spanning all blocks. In block \(i\), introduce \(x_i\) and transport its copies across that block. A local accumulator computes \(m_i x_i-b_i y\) by binary doubling with at most two signed additions per step. The final block computes \(-g y\) (its relation is equivalent to \(g y=0\)). Every transport and update has a new variable with coefficient one and a bounded-length attaching word. Cap each terminal accumulator and cap the first copy of \(y\) separately. The [private mapping-cylinder and cap construction](https://github.com/eliottcassidy2000/math/blob/f4c87d87159cae8b484570127d86617f651e85ac/research/euclid-hodge-fermat-sparse-saturation-optimal-degree.md) makes this a bounded-degree simplicial complex of size \(O(1+\log(g|B|))\).

After the unit eliminations, let \(e_y,e_i,e_g\) be the cochain coordinates of the read cap, the individual terminal caps, and the last terminal cap. Use the negative sign on the last cap, i.e. the relation \(-gy=0\). In top cohomology the rows give
$$
m_i e_i=0,\qquad e_y-\sum_i b_i e_i-g e_g=0.
$$
Thus the old top cohomology is \(\mathbf Z e_g\oplus B\), and **the single cochain \(e_y\) is exactly \(g e_g+b\)**. An interior triangle of the read cap represents \(e_y\) by relative disk orientation. For \(k>2\), take the product with a fixed triangulated \(S^{k-2}\), triangulate the product, and barycentrically subdivide; for \(k=2\) just subdivide. The top cohomology is the original \(H^2\) tensored with the sphere orientation cohomology. A single oriented top simplex inside the read cap times a sphere facet gives the same class: the product cell maps to the sum of its signed simplices with coefficients \(\pm1\). The size bound and bounded degree are preserved with constants depending only on \(k\).

## One ruling implements the joint read

Give even parity only to the vertices of the chosen top simplex. It is the unique all-even face before and after ridge packing. This is the minimum possible number of read faces for a nonzero free divisibility: with none, the ruling cochain is zero on the unmarked support. Pack the ridges by the [injective-label construction](https://github.com/eliottcassidy2000/math/blob/db5b1f33161bfd63dda27256f8bbd47aeb3be73a/research/euclid-hodge-fermat-sparse-saturation-optimal-degree.md#all-even-dimensions), using parity as part of the preliminary color and padding the two parity alphabets separately. This preserves the signed ridge-boundary matrix, the named read column, and their parity bits. It costs even degree \(O_k((1+\log(g|B|))^{1/k})\).

Leave exactly the packed top support unmarked. The [partite-complement presentation](https://github.com/eliottcassidy2000/math/blob/cc937edfcc128d2ee79b571f3e5b3a3776b445/research/littlewood-fermat-sparse-saturation-partite-complex-torsion.md) identifies the quotient by the marked planes and hyperplane with the top cohomology presentation. The original torsion is \(B\); the one ruling adds the relation \(gx+b\). The original \(B\) injects because the new relation has nonzero free coordinate. Conversely the standard lift-of-a-generator presentation of an extension by \(C_g\) shows that these realize every extension, with changes \(b\mapsto b+gB\) corresponding to changes of lift. In lower degree the augmented ridge matrix has at most \((k+1)d^k+1\) rows and each column has norm at most \(\sqrt{k+2}\). Hadamard on the maximal-rank minors bounds its torsion product, which is \(g|B|\). This gives the matching lower bound.

### What the ruling difference forgets

The ruling difference is twice one ruling modulo the hyperplane. Its extension datum is \(2b\) in \(B/(2g)B\). The kernel of the resulting map \(B/gB\to B/(2g)B\) is exactly the image of the order-two subgroup \(B[2]\): \(2b=2gc\) is equivalent to \(b-gc\in B[2]\). Thus all odd-primary extension data survive; any information loss is precisely that image of the old two-torsion.

These are actual marked plane classes and a ruling on complex Fermat models, not a transport theorem to the pinned residue.
