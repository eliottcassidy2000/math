# Distinct columns, multiplicative gates for Collatz, and the marked Ogg ports
2026-12-09. **PROVED:** an exact endpoint information identity, a necessary multiplicative gap bound for hypothetical divergent orbits, and an equivalent finite-window target for ruling out divergence. **FINITE-EXACT / PROVED under the indicated marking:** the square-sum ports 8 and 9 correspond to \(C_8,C_4\) in the archived Ogg probe code, and to two different concrete descent cylinders. **OPEN:** forcing every stabilized positive address to cross the budget, and excluding all positive cycles other than the known cycle.

Inheritance: [tensor rank and finite carry](collatz_tensor_rank_budget_20261209/README.md), [the two-register endpoint estimate](collatz_tensor_endpoint_capacity_and_summable_carry_20261209.md), [dyadic survivor counts and height](collatz_affine_height_survivor_cones_20261209/README.md), [the coalescence Gram and geometric torsion at 15](collatz_coalescence_occupancy_ogg_torsion_fifteen_20261209.md), [square-sum 8–9 endpoint frames](square15_endpoints_and_343_split_clock_20261209.md), [Mazur torsion labels compressed through four Ogg primes](cube_ogg_torsion_cut_code_20261203/README.md), and [the new seven-step gate and injective all-bad sector](collatz_fifteen_gate_and_injective_survivor_tensor_20261209.md). The preserved objects are exact endpoint equality, actual time order, and marked arithmetic coordinates. None is obtained by forgetting the other two and assuming independence.

## 1. The binary square matrix and the exact information loss

Use the shortcut \(T(n)=n/2\) on evens and \((3n+1)/2\) on odds. On a dyadic interval \(I\) of length \(N=2^k\), the \(k\)-parity-word covering is the full binary tensor \(\{0,1\}^k\), one word per row. Write \(f=T^k\) on this interval. Put a 1 at \((x,f(x))\) and zero elsewhere. The rectangle can be padded into a square on the union of the input and output names. It is a binary **functional** matrix, not a tournament: the latter requires exactly one of the two off-diagonal entries of every opposite pair to be 1, and fitting those extra comparisons would fabricate transitions here. The integer Gram of the functional matrix is block diagonal with all-one blocks up to permutation; its rank is the number of occupied columns in any field (each nonempty block has rank one).

For \(S\subset I\) drawn from a single nonrepeating trajectory, \(f|_S\) is injective. Let \(m=|S|>0\) and \(m_y=\#f^{-1}(y)\) on the full interval. Equip \(S,I\) with their uniform measures \(Q,P\). Then, with natural logarithms,
\[
 \log(N/m)=D(f_*Q\Vert f_*P)+\frac{1}{m}\sum_{y\in f(S)}\log m_y.
\]
Proof: \(f_*Q\) is uniform on the chosen columns and \(f_*P(y)=m_y/N\); expanding the divergence gives the equality. Equivalently the second term is the conditional divergence needed to pick one row in each selected column. It is information lost on projecting the tensor to output columns, not an independent bit cost.

For any set of columns \(U\), write \(p=f_*P(U),\,q=f_*Q(U)\). Projecting onto the indicator of \(U\) (log-sum) gives the exact necessary inequality
\[
 d_{\rm Bern}(q\Vert p)+m^{-1}\sum_{y\in f(S)}\log m_y\le \log(N/m).
\]
If \(U\) is the exceptional upper range and \(q=1\), the number of allowed selected columns is at most the exceptional row count divided by the geometric mean of their full fiber sizes. If all chosen columns are singleton fibers this yields **no extra penalty**. This is an honest relationship between the lower-half marginal and injectivity, not an assumption that an individual orbit samples the marginal.

On \([1,2^k]\) all words with \(3^{o_k}\le2^{k-2}\) land in the lower half, by the affine intercept bound \(B\le(3/2)^{o_k}-1\). The remaining tensor weights contain \(O(2^{\gamma k}/\sqrt{k+1})\) rows where \(\alpha=\log_3 2\), \(\gamma=H_2(\alpha)=0.949955527\ldots\). Thus a forward invariant injective set has occupancy \(F(k)\le F(k-1)+O(2^{\gamma k}/\sqrt{k+1})\), and the inherited shell sum gives tail logarithmic debt \(\epsilon(x)=O(x^{\gamma-1}/\sqrt{\log(2x)})\) whenever that tail remains above \(x\). This is a pointwise estimate on a simple trajectory.

## 2. New target: every divergent orbit must bridge every sufficiently high logarithmic gate

For an actual trajectory \(x_j=T^j(n)\), write \(L_j=o_j\log3-j\log2\) and \(D_j=\sum_{i<j,\ x_i\text{ odd}}\log(1+1/(3x_i))\). Then \(\log(x_j/n)=L_j+D_j\). If it is divergent, the occupancy bound gives \(D_\infty<\infty\); also \(x_j\to\infty\), so \(L_j\to+\infty\). Two different indices cannot have equal \(L\), by unique factorization. Successively choose \(i_0=\arg\min_{t\ge0}L_t\), \(i_{r+1}=\arg\min_{t>i_r}L_t\). These minima exist and are unique; the indices increase without bound. Write \(u_r=x_{i_r}\).

Every \(u_r\) is a **pure coefficient survivor**: all future coefficient discrepancies relative to it are nonnegative. Its actual future therefore never falls below \(u_r\). Moreover
\[
 0<L_{i_{r+1}}-L_{i_r}\le L_{i_r+1}-L_{i_r}\le\log(3/2).
\]
Adding the debt of the intervening segment, which is at most the entire tail debt \(\epsilon(u_r)\), proves
\[
  u_r < u_{r+1}\le\tfrac32 u_r e^{\epsilon(u_r)}
           =\tfrac32 u_r+O\!\left(u_r^\gamma/\sqrt{\log(2u_r)}\right).
\]
So divergent orbits would force an unbounded chain of genuine positive, stabilized, nonnegative-prefix seeds with relative gaps asymptotically at most \(3/2\), not just a nonempty exceptional set.

Consequently, to exclude **all divergence**, it suffices to fix any \(\lambda>3/2\) and certify at an unbounded sequence of heights \(X\) that the whole integer window \((X,\lambda X]\) contains no pure coefficient survivor. Each such finite-window certificate can be given by, for each row, a marked prefix with \(3^{o_j}<2^j\) (the crossing times need not agree). If divergence is absent, every positive seed has such a prefix: nonnegative prefixes imply no first descent and a positive periodic trajectory must have strictly contracting coefficient over each full period, because its intercept is positive. Thus, for any fixed \(\lambda>3/2\), the existence of these arbitrarily high covered gates is **equivalent to absence of divergence**. This is weaker in what needs certifying on any single scale than eliminating all stabilized addresses, and does not exclude an exceptional cycle. We have not established such a sequence of gates. The known proportion bound cannot imply it: a set with only \(O(\log X)\) points below height \(X\) can already have multiplicative gaps bounded by \(3/2\). More concretely, the concurrent seven-step moving-port construction supplies \(15^\ell\) legal finite all-bad words and an injective landing-column family at **every** depth \(\ell\). Most rows can descend while the whole observed exceptional sector remains collision-free, with stabilization still unknown.

## 3. Ogg code at the physical 8 and 9 ports

Take the inherited four Ogg-probe bank \(11,31,41,71\), the Mazur type \(G\), \(a_p=[|G|\mid p+1]\), and \(e=[\dim_{\mathbb F_2}(G/2G)=1]\). Let \(b(G)\) have little-endian bits \((a_{11},a_{31},a_{41}\oplus e,a_{71}\oplus e)\). The restricted linear compression from the [cube/Ogg proof](cube_ogg_torsion_cut_code_20261203/README.md) misses the numeric word 14. Translate the code by XOR 14 to put the deleted port at 0. The resulting literal square-sum vertex labels in order are
\[
 1,\ C_{10},\ C_3,\ C_2{\times}C_4,\ C_2^2,\ C_9,\ C_2{\times}C_6,\ C_8,\ C_4,\ C_7,\ C_{12},\ C_2{\times}C_8,\ C_2,\ C_5,\ C_6 ,
\]
where the first \(1\) is the trivial type. In this convention **8 is \(C_8\); 9 is \(C_4\)**. They differ only in the \(p=11\) flag: \(4\mid12\) and \(8\nmid12\), while the other three probes agree after the common even-cyclic correction. The port switch can be read as toggling that comparison, and \(C_4\) is the quotient of \(C_8\) by its order-two subgroup. The odd numerical label 9 is **not** a cyclic-nine torsion assertion: \(C_9\) is label 6. These are 15 **types**, not a single rational torsion group of order 15, nor the 15 nonzero vectors of the geometric genus-two 2-torsion model. No Ogg implication for Collatz is used.

To link the concurrent gate, its good free bits miss the four-ones word rather than zero, so complement these normalized physical bits. Reading the free bits low-to-high in the seven-step word \(1w00\), the 8-port becomes \(1111000\), with least positive source \(15\) and endpoint \(10\). The 9-port becomes \(1011000\), with source \(89\) and endpoint \(19\). Both are actual Collatz descents, but the physical port designates the cylinder by a labeling choice; it does not mean that 8 or 9 themselves follow those words. The occurrence of seed \(89\) does not make it an Ogg probe; the only differing probe is 11.

The binary four-wire model itself shows why replacing XOR by integer reflection must retain carry. In order from low to high bit \(x_0,\ldots,x_3\), the fold \(R:x\mapsto-x\bmod16\) is
\[
 (x_0,\ x_1+x_0,\ x_2+(x_0\vee x_1),\ x_3+(x_0\vee x_1\vee x_2)),
\]
and the seam \(S:x\mapsto9-x\bmod16\) is
\[
 (1+x_0,\ x_1,\ x_2+x_1,\ 1+x_3+(x_1\vee x_2)).
\]
Here plus means XOR. The fold has exact Boolean multilinear degree three, the seam degree two. Their product \(SR:x\mapsto x+9\) has cubic top-bit carry \(x_0x_1x_2\). These degrees are for the specified probe coordinates, not invariant under every re-encoding. Thus the affine tag of the deleted port, the carry needed to transport it, and the existence of a genuine time-order descent are separate pieces of data.
