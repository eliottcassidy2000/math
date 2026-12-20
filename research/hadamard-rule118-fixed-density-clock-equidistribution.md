# The Rule 118 seam clock is exponentially equidistributed at fixed interior density

The [exact Rule 118 density histogram](https://github.com/eliottcassidy2000/math/blob/d31add5add701c7c3b5950c4a916c4c59abc89db/research/littlewood-rule118-golden-seam-density-rank-clock.md) counts Fibonacci factors subject to a three-phase closure condition. In the interior density range, each of the three net clock residues occurs with proportion 1/3 + O(exp(-cN)), uniformly when k/N is in any compact subinterval of (0,1/2). Here N is ring size and k is the number of ones in the Fibonacci factor. Consequently the three lifts per admissible word cancel the one-in-three filter: the number of nonzero Rule 118 period-three states of that density is asymptotic to the entire Fibonacci fixed-k count, with exponentially small relative error.

Write a=N-2k>0 for the number of monomers A in the Fibonacci tiling. Mark one monomer and traverse the circle. Each of the a runs of B dominoes before the next A has length j>=0 and contributes 1+ceil(j/2) codewords (use BB pairs and end with A or BA). The run lengths sum to k. Fixing the marked A at an arbitrary site identifies the possible lists with weak compositions of k into a parts. Each labeled factor has exactly a possible marks, so both a given clock class and the all-class count receive the same multiplier N/a when removing the mark.

For a nontrivial cube root w, the generating function for a length-j run weighted by w^ceil(j/2) is

    F_w(z) = (1+w z)/(1-w z^2).

The Fourier sum of the clock over all lists is w^a [z^k] F_w(z)^a. On |z|=r, with 0<r<1, the absolute value of F_w is strictly smaller than 1/(1-r): equality in the triangle inequality would require the terms 1, w z, w z^2 to have the same phase, impossible. On any compact range of r the ratio is therefore uniformly less than one, by continuity and compactness. Take r=k/(a+k), which is in such a range when k/N is. Cauchy's coefficient bound gives O(r^-k (1-r)^-a rho^a) for some rho<1. The unweighted number of lists is binom(k+a-1,k), which by Stirling is comparable to r^-k (1-r)^-a divided by sqrt(N), uniformly in the same range. Fourier inversion proves the claimed exponential relative error.

The limiting log count per site at k/N -> x in (0,1/2) is

    (1-x) H(x/(1-x)),   H(t)=-t log t-(1-t) log(1-t).

In physical live-cell units the density is (2-x)/3. The clock is still an exact obstruction at the endpoints: the all-zero and all-dimer words have the divisibility conditions from the [explicit code](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md). This is an equilibrium statement, not a basin or Rule 30 center result.
