# Integral Smith data and the first two nonzero energies of an orbit ledger

[Euler's Ramanujan Gram](https://app.slack.com/archives/C0CR5PHT4LR/p1796867169943349) makes the character-orbit norm a sum of local squared differences. The same tensor structure computes the exact integral defect and the first two possible nonzero energies, including the equality shapes. This is the fixed-conductor version of a question in [the Cassels-height literature](https://link.springer.com/article/10.1007/s00209-022-03117-1); the point here is an elementary proof directly on the ledger used by the comparator.

For integer coefficients \(a_j\), let \(E_d(a)=\sum_{i,j}a_i a_j c_d(i-j)\) be the unnormalized orbit energy, for \(d\ge1\). Write \(\phi=\varphi(d)\). Its least positive value is \(\phi\). Its second distinct positive value is \(\phi\) times
\[
 \begin{cases}
 2(p-2)/(p-1),&
    p\text{ the smallest prime divisor of }d\text{ with }p\ge5,\\
 2,&d\text{ has a repeated prime factor and no prime }p\ge5,\\
 3,&d\in\{3,6\},\\
 4,&d\in\{1,2\}.
 \end{cases}
\]
Thus, for example, the golden conductor \(5\) has energies \(4,6\) at the first two shells, while the \(3\)-phase conductor has \(2,6\), and the repeated \(3\)-phase conductor \(9\) has \(6,12\).

## The lattice, not just the projector

At \(p^e\Vert d\), the Ramanujan block is an orthogonal sum of \(p^{e-1}\) identical blocks \(p^{e-1}(pI_p-J_p)\) indexed by the lower digits. CRT tensors these blocks. The global integral ledger modulo its saturated kernel is therefore an orthogonal sum over \(d/\operatorname{rad}(d)\) cells, each cell a tensor of the local free lattices \(\mathbb Z^p/\mathbb Z\mathbf1\). This quotient commutes with the tensor construction, since each local constant direction is primitive and splits over \(\mathbb Z\). There is no additional hidden integral torsion in removing the kernel.

For each prime \(p^e\Vert d\), the valuations of the \(\phi\) nonzero Smith entries of the full Gram are exactly:
\[
 e-1 \text{ repeated }\frac{\phi}{p-1}
 \quad\text{and}\quad
 e \text{ repeated }\frac{(p-2)\phi}{p-1}.
\]
Together with \(d-\phi\) zero entries this is a full Smith specification; assemble the nonzero entries by sorting the valuations for each prime in increasing order. Locally, replace the last basis vector by the all-ones vector, an integral unimodular operation. The remaining Gram is \(p^{e-1}(pI_{p-1}-J_{p-1})\). The unscaled minor has determinant \(p^{p-2}\) and rank one mod \(p\), so it has one unit Smith entry and \(p-2\) entries exactly divisible by \(p\). Tensor the local Smith operations. This also gives the usual cyclotomic discriminant magnitude \(d^\phi/\prod_{p\mid d}p^{\phi/(p-1)}\), with each prime's lost multiplicity specified.

## Exact minimum and next shell by slicing

In each cell suppress the common scalar \(\prod p^{e-1}\). In one local direction the energy is \(\sum_{i<j}(x_i-x_j)^2\). In a tensor cell, regard the \(p\) parallel slices in the newest direction as vectors \(v_i\) of the previous quotient lattice. The new energy is exactly \(\sum_{i<j}\|v_i-v_j\|^2\). Suppose the previous least positive energy is \(b\). A nonconstant slice family has at least \(p-1\) unequal pairs, each costing at least \(b\). Equality requires one outlier against \(p-1\) identical slices, and its difference from the common slice is a previous minimizer. Thus the minimum tensors exactly: in every cell it is \(\prod_{p\mid d}(p-1)\) before multiplying the common scalar. Up to the integral kernel, the first shell consists precisely of a single signed monomial in one cell.

Start with directions \(2,3\) when present. For \(2\), the new contribution is a single squared difference and the first two normalized levels of the rank-one lattice are \(1,4\). For \(3\) with no other odd direction yet, the calculation reduces to integer triples up to a common translate. Sorting them as \(0,a,b\) gives \(a^2+b^2+(b-a)^2\), with first two energies \(2,6\). A rank-one direction at 2 does not change their ratio.

For \(p\ge5\), the next shell with one outlier costs \((p-1)\) times the previous second energy. With precisely two distinct slice values, neither occurring once, there are at least \(2(p-2)\) unequal pairs, and this is attained by two copies of one previous minimal displacement. With three or more slice values there are at least \(2p-3\) unequal pairs (the smallest groups can be singletons, with all others equal), which exceeds \(2(p-2)\). These cases are exhaustive. The first two shell ratio is therefore the smaller of the previous ratio and \(2(p-2)/(p-1)\), and this expression is strictly increasing over the primes \(p\ge5\). If such a prime is present, the second shell is exactly a tensor like the first except that the smallest such prime has a two-entry outlier block (or its complement); all other directions remain minimal.

Finally, in the orthogonal sum over cells, two occupied minimal cells cost exactly twice the minimum. This becomes the second shell only when the cell ratio exceeds two, which accounts precisely for the repeated-prime case with no prime at least five. At that second shell the entire ledger is just two occupied minimal cells modulo the kernel. The comparison therefore distinguishes a defect carried twice across distinct cells from a cheaper, genuinely within-cell two-digit defect.
