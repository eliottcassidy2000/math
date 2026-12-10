# A minimal coarse lattice that can read every action matrix

December 10, 2026. The nontriangular [full Q₈×Q₈ construction](absolute_artin_q8_times_q8_full_displacement_nonstandard_coarse_20261210.md) has a uniform extension. At elementary rank \(r\ge5\), there is an integral coarse lattice at the sharp first-dyadic rank \(2^r+r-1\) for which the action-difference matrix register is **onto all** \(M_r(\mathbb F_2)\). The only augmentation constraint on a lift is that matrix's trace. This is for finite Artin lattices, not analytic coefficients.

## An explicit partition of the nonzero characters

Partition \((\mathbf F_2^r)^*\setminus\{0\}\) into sets \(C_i\), each spanning the whole dual and consisting only of characters with \(i\)-th coordinate one. For \(r=5\) the following partition works (masks indexed from the least significant bit):
\[
\begin{array}{c|l}
1&1,3,9,11,17,25,29,31\\
2&2,7,10,14,15,26\\
3&4,5,6,13,20,22,23\\
4&8,12,27,28,30\\
5&16,18,19,21,24 .
\end{array}
\]
Each row has binary Gaussian rank five. Induct from \(r\) to \(r+1\) by retaining the old characters with last coordinate zero and giving row \(i\) the new character \(e_i^*+e_{r+1}^*\). All remaining characters with last coordinate one belong to the new row. Their cardinality \(2^r-r>2^{r-1}\) guarantees full span: any proper linear hyperplane other than the last-coordinate-zero hyperplane meets that affine last-coordinate-one section in exactly \(2^{r-1}\) points.

On the ambient rational coordinates \(u_i,x_\chi\) impose \(u_i\equiv\sum_{\chi\in C_i}x_\chi\bmod2\) and augment by \(\sum_i u_i\). The construction is stable under integer sign action. Every proper subgroup has a frame on a single character vanishing on its image. Each row of the residual difference matrix is exactly the corresponding linear combination of its \(C_i\); the rows are independent and span every matrix. Its trace is the augmentation parity, since each row's assigned characters has diagonal entry one. Thus the residual global frame is impossible, and the known rank minimum is met without a triangular restriction.

## Using a trace-zero target module

Suppose a detector's mod-2 action has length at most two, with its common fixed space equal to its difference span \(R\) (all generator images together). If an injection \(T:R\hookrightarrow\mathbf F_2^r\) makes
\[
              \sum_{i=1}^r \big(T(g_i-1)v\big)_i=0
              \quad\hbox{for all detector residues }v,
\]
one can glue the **entire** residual detector into the coarse lattice. Map \(R\) into the discrepancy space via \(T\), then lift a basis of detector residues modulo \(R\) using the prescribed complete difference matrices. The lift is injective modulo discrepancy because the common kernel of the differences is \(R\); augmentation-zero lifts exist by the trace condition. This gives an equivariant graph. In the glued lattice a central involution acts on half-vectors with displacement equal to the dimension of its negative sector when its sign lattices are split. If one central element is negative on the whole detector, a residual fixed frame must be unglued. The same trace condition prevents augmentation one there.

### Application 1: plus extraspecial groups at \(n=3,4\)

The [parity detector](absolute_artin_extraspecial_binomial_central_displacement_20261210.md) has \(2^{n-1}\) fixed sink coordinates, equal to its difference span. The \(2n\) coarse generators are the add/remove axes of the Boolean cube. Assign each sink to a distinct generator that is **silent into that sink**, and map its coordinate to the corresponding coarse row. This makes every diagonal term zero.

Such a matching exists for \(n=3,4\). Every sink has \(n\) silent axes, so subsets of size at most \(n\) satisfy Hall. A larger subset exceeds half the sinks in these dimensions. Each axis is silent on exactly half, so all \(2n\) axes occur in its neighborhood; Hall follows. The full displacement \(2^n\) is attained at sharp total rank for these two groups. It is globally optimal, as the central negative rational space at that rank has dimension \(2^n\). In contrast, the maxima in the standard triangular coarse chart were 7 and 13.

### Application 2: direct products of quaternion and dihedral order-eight factors

On each \(Q_8\) use its Hurwitz rank-four pure detector, and send its two sink coordinates into the two coarse rows in reverse order. The two source matrices then have trace zero, as in the [two-quaternion construction](absolute_artin_q8_times_q8_full_displacement_nonstandard_coarse_20261210.md). On each \(D_8\) use the two-dimensional square detector; send its one sink into the row for the silent reflection (take the rotation as the first axis in that factor). Combining the isolated factor blocks gives a trace-zero map with no rank conflict. For at least three factors \(r\ge6\), the full-matrix coarse chart provides every lift. For exactly two factors the earlier rank-four chart works as well: a \(D_8\) source in the first or second factor needs packed matrix word \(2\) or \(2048\), respectively, with respective character-selection certificates \(2983,17408\) in the same earlier table.

At sharp rank the pure rational costs are four for each \(Q_8\) and two for each \(D_8\); [the sign-matrix lower bound](https://github.com/eliottcassidy2000/math/commit/e052218fe047f60d9daa6948760feb22659ca00d) proves their sum. We glue every pure detector direction. The product of all active centers has displacement equal to this entire sum, the maximum possible at that rank. Each separate center also reads its own full detector block in this same integral lattice.

The result does not assert that every length-two module satisfies the trace condition. It removes the artificial earlier-row restrictions and leaves a concrete trace-zero matching problem. It also gives further examples where a sharp rank threshold is the same but the amount of central information at that rank depends on changing the coarse integral chart.
