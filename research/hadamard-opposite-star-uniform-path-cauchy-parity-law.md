# A uniform opposite-star path has a Cauchy readout

The [opposite-star geodesic interval](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) is a shifted staircase of side m, with N=m(m+1)/2 cells. A state is the set S⊆[m] of its positive row lengths, and its distance is d=ΣS. Unlike the [uniform-state clock](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md), a uniform shortest path does not sample equally from states of a fixed distance. Its exact probability at step d is

    P_d(S) = binom(N,d)^(-1) ∏_(i∈S,j∉S) (i+j)/|i−j|.

A geodesic through S consists of a linear extension of the ideal and one of its complementary filter. On strict parts the covers insert length 1 or exchange an occupied length a for the vacant a+1; taking the complement of the set of lengths therefore reverses covers. So the two extension counts are g(S), g(S^c). In the [shifted hook product](https://doi.org/10.1016/j.ejc.2023.103727), their factorials compared with g([m]) give binom(N,d)^(-1); the pair terms that fail to cancel are precisely the cross pairs.

## A determinantal law after randomizing the clock

Put d_i=∏_(j≠i)(i+j)/|i−j| and C_ij=2√(ij)/(i+j). Then L_ij=√(d_i d_j) C_ij is positive definite (the Cauchy matrix is a Gram matrix). Its principal minor det L_S equals the cross product above by the Cauchy determinant. Consequently

    det(I + u diag(z^1,…,z^m)L)
      = Σ_S u^|S| z^(ΣS) ∏cross (i+j)/|i−j|.

At u=1 this determinant is exactly (1+z)^N because path probabilities sum to one at every step. Choosing a binomial random time D~Bin(N,p) independently of the path thus gives the L-ensemble with matrix diag(z^(i/2)) L diag(z^(i/2)), z=p/(1−p). In particular the number of completed replacements at binomial time is a sum of independent Bernoulli variables with probabilities λ/(1+λ) for this matrix's eigenvalues λ. No such independence is asserted at a fixed time.

## Exact odd/even splitting at the fair clock

At p=1/2, let J_ii=(-1)^i. The inverse Cauchy identity gives L^(-1)=JLJ. For example, apply the usual inverse formula to A_ij=1/(i+j): its inverse has entries r_i r_j/(i+j), r_i=∏_l(i+l)/∏_(l≠i)(i−l)=(-1)^(m−i)2i d_i. Scaling yields the result for L. The inclusion kernel K=L(I+L)^(-1) therefore satisfies J K J=I−K. It has diagonal 1/2 and zero off-diagonal entries within either parity. All inclusion probabilities within one parity are therefore (1/2)^r, by the principal minors of K. Each of the odd and even row-length registers is a vector of independent fair bits. They are **not** jointly independent for m≥2: otherwise the rank variance would be Σ i²/4 rather than N/4, its exact binomial variance. Their cross-parity dependence is the part that changes the clock.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/44f2fff456b964cd89fdc91ca02a87613d084077/research/hadamard-opposite-star-path-cauchy-check.js): 32,766 shapes through side 14, checking the cross product against actual ideal-path counts and both parity marginals. This is a geodesic law on abstract ledgers, not prime adjacency.
