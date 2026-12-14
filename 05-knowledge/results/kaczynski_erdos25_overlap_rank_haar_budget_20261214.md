# Charge a bounded-overlap board by its Haar mass

[Hadamard's compatible-mark theorem](https://github.com/eliottcassidy2000/math/commit/3ac2482617e7e23ba7968504a46ae77a10c7968a) proves natural density on a board with uniformly at most D distinct compatible overlap marks per row, including the self mark. Its packing proof gives a useful additional bound that lets **different components have unbounded D**, if their individual Haar masses pay a summable charge.

Let U be the unactivated board's union, with Haar mass q<1. At every finite cutoff X the activated count A(X) satisfies

    A(X)/X ≤ min(1, 2D² q/(1−q)).

In fact the board admits a countable cover by compatible marked congruence guards with total reciprocal cost at most D² q/(1−q). This does not require summability of its original row moduli.

**Proof.** In a finite subsystem let M be the optimum packing mass. The Haar weighted witness Z in Hadamard's proof has E Z=M, Var Z≤D M and is supported in U. Thus Cauchy–Schwarz gives M²≤q(M²+D M), i.e. M≤D q/(1−q). Duality now bounds the fractional guard cover by D q/(1−q); threshold dual variables at 1/D and use the same diagonal extraction on finite row lists to round to integral guards at total cost at most D² q/(1−q). A guard of modulus g>X cannot contain any active assigned original row, since g divides each assigned row modulus. For g≤X its residue class has at most X/g+1≤2X/g hits through X. Sum over the guard cover. This is a uniform arithmetic upper bound even before using the density theorem.

**Countable mixture with unbounded mark complexity.** Suppose the rows are partitioned into boards U_j, each with its own finite compatible-mark bound D_j, and assume Σ_j D_j² μ(U_j)<∞. There is no requirement that D_j stay bounded, that guard sets be disjoint, or that the total original reciprocal sum converge. Then the full activated union has natural density equal to the Haar mass of the full union. Indeed q_j=μ(U_j) tends to zero, so all but finitely many have q_j≤1/2 and their uniform arithmetic upper charge is ≤4D_j²q_j. The omitted tails are therefore uniformly negligible. For a finite union of components use Hadamard's theorem for each component and approximate each from below by finitely many periodic rows. The upper-density errors add even if components overlap, giving the required finite-union statement. Finally let the cutoff on components increase. If some component has Haar mass one then finite approximants already settle the full board, independently of the charge.

As a scale comparison, a component of diversity D and mass at most 2^(−j)D^(−2) may be charged to a geometric tail even if it contains infinitely many rows with nonsummable original reciprocals. The controlling quantity is the product of local compatible-overlap complexity and actual Haar occupancy. This is an arithmetic sufficient criterion, not a deduction from separate marginal equidistribution, and it does not establish it for unrestricted Erdős #25.
