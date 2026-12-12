# Brualdi–Li maximizes Perron radius but not the optimized Hamiltonian saddle

The [uniform Perron trial](./hadamard_brualdi_li_pair_doubling_even_saddle_bound_20261212.md) only charged tanh(1)/r² per blown-up vertex. Varying the weights according to the actual scores gives a sharp leading coefficient of 1 on the even orders r≡2 mod 4. It also proves that the Brualdi–Li quotient does **not** maximize the true equal-size Hamiltonian exponential factor, for all sufficiently large orders on that progression.

Write D for a tournament adjacency matrix on r even vertices, k=(r−1)/2, s=D1−k1, and z₀=log(1+1/k), the hypothetical same-order regular benchmark. Let L(D) be the saddle maximum of the mean log z_i over ρ(D diag(exp z_i−1))≤1. Relative to the benchmark the Hamiltonian exponential factor per vertex decreases by exp(−[L(D)−log z₀]).

## A feasible score-weighted point, not a formal variation

In the near-regular regime ||s||²≤r, put y=1+s/k and h=Dy, with positive entries for large r and strongly connected D. Define w_i=y_i/h_i and z_i=log(1+w_i). Then D diag(w)h=h, so the point is exactly feasible and critical in the radial direction, independent of any approximations. With b=s+Ds/k, expansion of
```
log(k w_i)=log(1+s_i/k)−log(1+b_i/k)
```
gives the following lower bound on the actual saddle penalty:
```
L(D)−log z₀ ≥ ||s||²/(r k²) + ||Ds||²/(2 r k⁴) + O(r^(-5/2)).
```
Here Σ(Ds)_i=−||s||² because column scores are k−s_i, and sᵀDs=−||s||²/2 from D+Dᵀ=J−I. The cubic terms are O(r^(-5/2)) uniformly: both ||s|| and ||b|| are O(√r), so the sum of absolute cubes is O(r^(3/2)). Passing from log w to log log(1+w) changes the mean difference from the common benchmark by O(r^(-3)). In fact η_i=log(k w_i) has mean O(r^(-2)) and mean square O(r^(-2)), implying mean(w_i−1/k)=O(r^(-3)) and mean(w_i−1/k)²=O(r^(-4)); Taylor-expand the smooth factor log(log(1+w)/w) at 1/k.

In particular half-integrality gives ||s||²≥r/4 and the leading universal lower bound 1/r². The regime ||s||²>r already has more penalty from the uniform point: normalize the Perron vector to 1+u with sum u=0. Then ||s||²≤(3r²/8)||u||² by projecting the skew adjacency onto 1-perp and using its paired singular values, and the Perron gap is exactly r||u||²/[2(r+||u||²)]. This gives a gap at least (4/3+o(1))/r, more than enough. Thus the lower bound holds uniformly over strongly connected even quotient tournaments.

## A different doubled base attains the leading bound

Take r=2n with n odd, and signed-double a **cyclic regular** base on n vertices with all inside signs aligned. Translations of the base are transitive separately on the plus and minus classes, so the unique equal-size saddle has constant weights in each of those two classes. On that two-class quotient the adjacency read is
```
[[a,a+1],[a,a]],    a=(n−1)/2,
```
up to swapping signs. Its weighted Perron radius is symmetric in the two weights (the diagonal coefficients are equal, and only their product enters the off-diagonal term). Uniqueness of the positive saddle therefore forces the weights equal. Hence the actual saddle is given by the uniform radius a+√(a(a+1)), with Perron penalty Δ=a+1/2−√(a(a+1))=(1/2+o(1))/r. Its actual exponent penalty is (1+o(1))/r².

By contrast in the Brualdi–Li signed double of the transitive base, s has pair coordinates (0,1/√2), and Ds has minus-coordinate B1/√2−1/(2√2). Here B is transitive skew and B1 has entries n−1,n−3,…,1−n. Thus ||Ds||²=(1+o(1))r³/48. The feasible score-weighted point charges Brualdi–Li at least (7/6+o(1))/r². It follows that for large r≡2 mod 4 the regular-base double has strictly greater Hamiltonian growth at the true saddle, although Drury's extremizer wins the uniform Perron comparison.

The factor swap isolates what the uniform weight misses: not just the score deviation s, but where the same deviation is sent by D. This is an asymptotic in quotient order of the exponential rate parameter; for each quotient order, the Hamiltonian paths are counted by subsequently taking the class sizes large.
