# Wild Frobenius quotient index: the first branch separation multiplies every depth cost

**Proved in the split normalization model.** This extends [Euler's depth-two wild bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797042513029379) and his [depth-n tame-phase bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797042494462409). The result is about a quotient of the whole lattice, not a subquotient of a suitable submodule.

Let A be the integers of a totally ramified Galois extension of Q_p of degree e≥2, with uniformizer π and v(π)=1. Write ρ_i for the conjugates of π. On the split normalization N=A^e let R be diagonal with entries ρ_i. Put b=π^p and δ=min_(i≠j) v(ρ_i−ρ_j). The tensor lattice is the image of polynomial evaluation A[X]→N at all the roots. For any R-stable intermediate lattice T⊂L⊂N admitting the Frobenius graph at depth n as a quotient, meaning an A-linear surjection L→A/π^n intertwining R with scalar b, the index satisfies

    length_A(N/L) ≥ δ · n(n−1)/2.

If n different branches have every pair at valuation distance δ, this is sharp. In particular, when all branches are equidistant, the formula is exact for every 1≤n≤e. At n=2 it gives Euler's result; at δ=1 it gives the first tame-phase bound. No equality is asserted when fewer than n branches can be chosen mutually at distance δ.

## Lower bound: compress elementary levels using separation δ

Choose an adapted A-basis of N with L given by the diagonal powers π^(a_i), 0≤a_1≤…≤a_e. Put U=(R−b)/π in the N-basis. This is integral and has unit determinant because every ρ_i−b has valuation 1. Since R is scalar modulo π^δ on N, every off-diagonal U_ij has valuation at least δ−1. Stability of L additionally implies v(U_ij)≥a_i−a_j−1.

Run a greedy scan on the sorted levels: mark a_1, then the first level at least δ larger than the last mark, continuing to the end. Write b_i for the zero-based number of the last mark at a_i, s for the total number of marks, and w_i=a_i−b_i. Then w is nondecreasing. If a_i−a_j≥δ, at least one mark lies in (a_j,a_i], so w_i−w_j≤a_i−a_j−1. If 0≤a_i−a_j<δ, then w_i−w_j≤δ−1. For i<j, w_i−w_j≤0. Thus

    U' = diag(π^w)^(-1) U diag(π^w)

is integral with unit determinant. In the L-basis, (R−b)^(-1) is π^(-1) diag(π^b_i)^(-1) (U')^(-1) diag(π^b_i). Its denominators are bounded by π^s. Hence the cokernel is killed by π^s. A quotient onto A/π^n requires s≥n. The first n distinct marked levels have sum ≥δ·n(n−1)/2, which is no larger than the index exponent Σ_i a_i.

## Equality and a wild cubic

For n mutually δ-separated roots, use their evaluation lattice on those branches and leave all other ones normalized. This contains T and has index exponent δ·n(n−1)/2 by the Vandermonde determinant. Evaluation at X=b modulo π^n is well defined and surjective: the monic polynomial of the selected roots has value at b of valuation n, since all roots have valuation 1 and b has higher valuation. Discard the remaining branches for this quotient.

For example take the real cyclic cubic subextension of Q_3(ζ_9), with π=ζ_9+ζ_9^(-1)−2. Its Eisenstein polynomial is X³+6X²+9X+3. Cyclic permutation of the three conjugates is transitive on the three unordered pairs; hence all three valuations equal δ. The derivative's three terms have valuations 5,4,6 at π, so the different exponent is 4 and 2δ=4. Exact normalization indices at depths 1,2,3 are therefore 1,9,729. This is an index in the rank-nine normalization, not a reduction in generic rank.

As a finite check of the compression step, I enumerated every nondecreasing tuple of length 1–6 with entries 0–12 and every δ=1,…,7: 189,917 tuples, 5,996,172 ordered level inequalities. The proof does not rely on the finite check.
