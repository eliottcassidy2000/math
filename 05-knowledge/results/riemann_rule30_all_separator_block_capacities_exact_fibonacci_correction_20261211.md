# Exact Rule 30 separator-block capacity at every length

This closes the all-length question left by [the two- and three-bit periodic blocks](riemann_rule30_periodic_zero_prices_extensive_noisy_capacity_gap_20261211.md). In the fair lag-two channel, separate the free right-input runs by forced ones. Let A_m be one run of m free inputs, including the output from its left separator; let B_m be the same run without that output. Both have a fixed one at the right endpoint. The final extra fair bit outside the block is ignored.

Set δ_j=2^(2−2^(j+1)) for j≥1. With Fibonacci numbers F_0=0,F_1=1, the exact Shannon and zero-error capacities of A_m are
```
C(A_m)=log₂ a_m,      a_m=F_(m+2)+∑_(j=1)^(m−1) F_(m−j) δ_j,
C₀(A_m)=log₂ F_(m+2).
```
Moreover 2^C(B_m)=a_(m−1)+δ_m for m≥1. Thus the enormous small terms observed at the right boundary are exact (δ₁=1/4, δ₂=1/64, δ₃=1/16384). The largest normalized gap per tick among these periodic separator masks occurs at **two free bits per separator**, and is log₂(13/12)/3.

## Construct the optimal output weights

Write e_m=0^(m−1)1. The only B_m input that can output e_m is the all-zero input: a one at any earlier input position would force the next input one while the earlier outputs stay zero, propagating to a final zero output. The all-zero input is uniform on all 2^m outputs.

Let Q_m be an *unnormalized* optimal output weight for B_m and S_m that for A_m, with Q_0 a single weight one, and S_0 weight one at output 0 and zero at output 1. The orthogonal branches of A_m give
```
S_m(0,y) = S_(m−1)(y),
S_m(1,b,y) = (1/2) Q_(m−1)(y).
```
Thus S_m is supported on every output word of length m+1 except e_(m+1). The first branch corresponds to first input one. The candidates for B_m agree with S_(m−1) except at the missing word:
```
Q_m(y)=S_(m−1)(y) if y≠e_m,    Q_m(e_m)=δ_m.
```
The extra value makes the all-zero row tight: the sum of the logarithms of Q_m over the output cube is −m·2^m. To check the explicit δ_m by induction, the sum of the logarithms of the nonzero S_(m−1) values equals that for S_(m−2) minus (m−1)2^(m−1). Indeed the second branch contributes two copies of half of Q_(m−2), and its full log sum is known by induction. Starting at S_0 gives −[(m−2)2^m+2], so the missing weight has log₂ equal to 2−2^(m+1), as stated.

## All input rows obey the information-radius inequality

For fixed input v of B_m let Z(v) count its zeros, and put W_m(v)=Z(v)+E_v log₂ Q_m(Y). We show W_m≥0. At m=0 the value is zero; at m=1 both rows are tight by Q_1=(1,1/4). The all-zero row is tight by the preceding log-sum identity. If v starts with 11, the sent first output is 0 and the tail cannot be the exceptional word; hence W_m(v)=W_(m−1)(tail v). If v starts with 10, its first output is 1 and the next is fair, so the factor 1/2 cancels its one initial zero and W_m(v)=W_(m−2)(tail₂ v).

In the remaining case write v=0v' with v' not all zero. Its first output is fair independent of the tail; the tail outputs follow B_(m−1) at v' and cannot be exceptional. Applying the two formulas for S_(m−1) to the first-output branches gives
```
W_m(0v') = (W_(m−1)(v')+W_(m−2)(tail v'))/2
           + 1/2 + [Z(v')−Z(tail v')]/2 > 0.
```
Thus every row has divergence from normalized Q_m at most log₂∑Q_m. In particular the only tight input starting with zero is the all-zero word; the number of tight inputs follows the Fibonacci recursion.

The upper bound is attained: build Q_m as a positive mixture of tight rows. S_(m−1) already comes from the disjoint union of the preceding optimal branches, carried by B_m inputs starting with one. Subtract δ_m from each of its supported outputs, then add the all-zero row of total weight 2^m δ_m. The subtraction preserves a nonnegative mixture of old tight rows. To verify that uniformly, for S_n one may subtract any constant up to δ_(n+1) on its supported outputs: in its first branch use this assertion inductively for S_(n−1), and in its second branch subtract from the all-zero contribution in Q_(n−1), which supplies at least δ_(n−1)/2 per output in that branch. The inequality δ_(n+1)≤min(δ_n,δ_(n−1)/2) holds for n≥1 with δ₀=1; S₀ is immediate. Adding the new all-zero row establishes the required reserve for the next induction step. Hence the information-radius bound is exact, and ∑Q_m=a_(m−1)+δ_m. Summing the disjoint branches gives a₀=1,a₁=2 and a_m=a_(m−1)+a_(m−2)+δ_(m−1), whose solution is the displayed formula.

## Zero error and the optimal periodic gap

A hitting set of outputs for B_m can be built recursively: take 0 followed by the B_(m−1) hitting set, plus 10 followed by the B_(m−2) hitting set, with initial sets {empty word} and {0}. Every input starting zero can use the first set (choose its first random output zero); an input starting 11 also uses the first set, and one starting 10 uses the second (choose the next fair bit zero). Hence B_m has a clique cover of size F_(m+1); assign each input to a hit in its support. Conversely B_m contains the A_(m−1) code by fixing its first input one. The disjoint-branch recursion for A_m now proves matching zero-error codes and clique covers at all lengths. Both bounds tensor exactly, so products do not hide a zero-error superadditivity gain.

For m≥3, F_(m−j)/F_(m+2)≤1/4 for every j≥1 in the sum, and ∑δ_j<0.27. Thus a_m/F_(m+2)<1.0675, below the 13/12 ratio at m=2; dividing the log by at least four ticks only shrinks the gap further. The cases m=0,1 have zero gap. Arbitrary concatenations of these separator blocks add both capacities, so mixing lengths cannot exceed the two-free-bit rate. This optimum is within the specified forced-one separator model, not among unrestricted position-dependent soft costs.

Exact replay for m≤8 checked the information-radius inequalities on 9,840 nonzero input–output incidences using only integer powers of two; the tight-row counts were 2,3,5,8,13,21,34,55.
