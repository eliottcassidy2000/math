# In the tame diagonal model, stable lattices are residue flags

The [ramified trace hull](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b3788cc1a1de79cafb3981667a49608cdc043fe7/research/hadamard-ramified-orbit-sum-trace-hull.md) need not equal a Galois-stable lattice. In the following tame cyclic model the entire discrepancy is a flag, and the projective scalar choice becomes a concrete rotation of an exponent histogram.

Assume L=K(pi), pi^e=varpi_K, where e is prime to the residue characteristic and K contains the e-th roots of unity. Write sigma(pi)=zeta pi for a primitive e-th root, and act coefficientwise on L^r in the common K-frame. Every Galois-stable full O_L-lattice M decomposes as an O_K-module into

    M = direct sum_(i=0)^(e-1) pi^i C_i,
    varpi_K C_(e-1) ⊂ C_0 ⊂ C_1 ⊂ ... ⊂ C_(e-1).

Here each C_i is a full O_K-lattice in K^r. Conversely every such flag gives a stable O_L-lattice. The base lattice of the trace hull is B=C_(e-1); the largest descended sublattice is the extension of C_0. Thus M is classified relative to B by a flag of subspaces in B/varpi_K B. In a base basis adapted to this flag,

    M=direct sum_j pi^(w_j) O_L b_j,      0<=w_j<e,

where w_j is the first flag stage containing the j-th basis direction. The list w_j is exactly the relative Smith vector in the trace hull.

**Proof.** The character projectors e^(-1) sum_(k=0)^(e-1) zeta^(-ik) sigma^k preserve M because their coefficients are integral. The character-i subspace is pi^i K^r. Multiplication by pi takes each grade into the next, and takes the last to the first via varpi_K. This yields exactly the chain constraints, sufficient because O_L is generated over O_K by pi. The base coefficient vectors are the C_i from the integral basis 1,pi,...,pi^(e-1), so their sum is B. For the descended core a base direction must be in every C_i. Any flag modulo varpi_K lifts to an adapted O_K-basis of B; a direction entering at stage w has coefficients in O_K for i>=w and varpi_K O_K for i<w, exactly pi^w O_L. In particular the bound e-1, the tame different exponent, is attained by a single direction.

**Exact projective scalar cost.** Replacing M by pi^k M changes the base hull independently on each adapted basis direction. The normalized defect list becomes ((w_j+k) mod e)_j, since a complete e-step shift is absorbed by the corresponding base direction's hull. Consequently in this common K-frame the sharp minimum determinant defect over scalar choices is min_(0<=k<e) sum_j ((w_j+k) mod e). The change from k to k+1 is r−e times the number of directions currently at e-1 (that is, r minus e multiplied by that count). This provides all e costs by one pass through the histogram. In particular some scalar makes M descend exactly iff all w_j are equal. This local grading calculation does not extend by the same character projectors to wild ramification.
