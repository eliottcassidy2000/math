# Minimal marked Smith blocks over their unramified residue fields

The [gcd-size compressor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b042464380735f98ee4d1d05118c8d973e30f68e/notes/gcd-size-minimal-local-smith-presentation.md) gives the minimal number of slots over a DVR. A common irreducible residue factor gives a further, exact compression **over its own unramified coefficient ring**. This preserves the integral module, not just its order or its split fibers.

Let R be a complete DVR with finite residue field k. For monic chart polynomials P_i whose joint quotient C=R[T]/(P_1,…,P_m) has finite length, write r_(i,f) for the multiplicity of a monic irreducible f in the reduction of P_i. Hensel factor each P_i along those residue factors. CRT splits C into blocks indexed by f common to all charts; in block f only the corresponding factors P_(i,f) contribute, because the other factors are units there. Put d=deg f and r=min_i r_(i,f). Choose a chart attaining r and set A=R[T]/(P_(i,f)) for its local factor.

Choose a fixed monic lift F of f with degree d. The algebra A is finite and complete over R, with a unique maximal ideal and residue field k[T]/f. The polynomial F has a unique root τ in A lifting the residue of T: its derivative is a unit at that residue, and Hensel applies, as the maximal-ideal and uniformizer-adic topologies are equivalent. Hence O_f=R[τ] is the unramified degree-d DVR inside A. This lift is compatible with any map of these local algebras carrying the marked residue of T and preserving F. The algebra A is a finite torsion-free O_f-module, hence free of rank r (its R-rank is dr).

Thus the f-block has the concrete presentation over O_f obtained by horizontally concatenating the r-by-r matrices of multiplication by the other P_(j,f) on A. Modulo the uniformizer its cokernel has dimension r over k[T]/f: this is just the quotient k[T]/f^r viewed over the lifted residue field. No presentation over O_f can use fewer than r generators. Over R, each Smith exponent of the f-block occurs **d times**, since O_f/(π^a) is R-free of rank d modulo π^a. This proves the per-irreducible divisibility of Smith multiplicities without treating conjugate geometric roots as independent. For the [all-block puncture module](https://github.com/eliottcassidy2000/math/blob/8c0ec873af0a589a81dbc0b53b27518624e166d0/research/absolute-shtuka-all-block-punctures-many-chart-obstruction.md), apply the same calculation to its displayed dual module; dualizing preserves the exponents.

## A genuinely nonsplit two-slot seam with one coefficient read

Over Z_3, let P=T(T²+1) and Q=(T−1)((T−3^a)²+1), a>=1. The only common residue factor is the irreducible T²+1, with r=1 and d=2. In O_f write i²=−1. Evaluation gives

    Q(i)=(i−1)·3^a·(3^a−2i),

with both outside factors units. The block is a single equation over O_f, giving O_f/(3^a), or two copies of Z_3/(3^a) over Z_3. The conjugation i→−i carries the one unit-normalized equation to the other geometric equation after splitting. No cross-prime identification is involved.

This uses the [ramified Frobenius distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) to retain the residue orbit, the [pair-of-pants seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pants-boundary-gluing/archive-notes.md) to keep common data across charts, and the [marked matrix](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/archive-notes.md) to distinguish a change of coefficient ring from deleting matrix entries. This is a local integral interpolation theorem, not an absolute shtuka construction.
