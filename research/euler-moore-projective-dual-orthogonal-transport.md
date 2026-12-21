# An exact 49-denominator transport between the two projective completions

In the conditional [projective exterior with two marked completions](https://github.com/eliottcassidy2000/math/blob/223e83f9c5a70376b2f218204ba03ca52195588a/research/hadamard-moore-projective-dual-completions-no-polarity.md), let N_P and N_H be the 2850-by-400 incidence matrices of lines against points and planes respectively. Let I_PH be the point-by-plane incidence matrix and J the all-ones matrix of compatible dimensions. The two completions are related by an exact orthogonal matrix
     
    T = (7 I_PH − J)/49
     
from the plane-coordinate space to the point-coordinate space. In fact T is the unique linear transport satisfying N_P T=N_H. This is not a permutation or an isomorphism of the two marked graphs.

For a given line L and plane H the product (N_P I_PH)(L,H) is 8 if L lies in H and 1 otherwise. Thus N_P I_PH=7N_H+J, while N_P J=8J, giving the transport relation directly. For either incidence matrix the column Gram matrix is 56I+J: two distinct points lie on exactly one common line, and the dual statement holds for two planes. They both have full column rank. The formula for T has row and column sums one (each incidence row has 57 ones), so Tᵀ J T=J. Substitution into the Gram identity gives TᵀT=I. If L is the shared exterior adjacency, then diag(I,T) conjugates the full block adjacency of the point completion to that of the plane completion, keeping every exterior coordinate fixed.

The denominator 49 is exact in the individual integral coordinate lattices (nonincident entries are −1/49). The common all-ones vector is unchanged. In the sum-zero integer lattice the denominator is at most seven, because T x=I_PH x/7 there.

Thus the comparison at all primes different from seven: T is integral and invertible at each of them. Only the prime seven can carry a defect between the two marked coefficient lattices. The sign and denominator of the transport are forced by incidence, not by choosing an abstract isomorphism between two equal spectra.
