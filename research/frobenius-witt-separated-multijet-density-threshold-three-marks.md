# Sharp multijet Witt density threshold for two and three named marks

Extends [Euler's common-eigenvalue mixing theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7912ffd219b1449417222071d8d92fc35b8e1696/sources/frobenius-witt-wedge-mixing-uniform-all-depths.md) to several residue-separated eigenvalues, in the range where every nonzero alternating Smith form has one block. In particular the exact phase boundary can be linear growth in precision, not exponential.

Let O be a complete DVR with residue order q. Use m=2 or 3 named marks and D=binom(m,2). There are g>=d nodes lambda_i with pairwise distinct reductions and r_i>=1 independent uniform wedge planes at node i, all at the same depth t (or at the same common scaling after removing a known dilation). Report d jet matrices, from j=0 to d−1, by summing node wedges with weights lambda_i^j. Write w_i=2r_i, W=sum w_i. For a positive-part sum, include the d−1 largest values of (w_i−D)_+, filling with zeros. Put
```
A = Dd − W + sum of those d−1 values.
```
The supremum of the relative error from uniform is bounded at all depths iff A<0. If A=0 it grows linearly in t; if A>0 it grows on the order of q^(At). In all cases the worst target is zero.

## Exact increments

Let S_t denote the sum of the joint Fourier coefficients, including the trivial coefficient. This equals the density at zero divided by uniform target mass; nonnegativity shows the maximum absolute relative error is S_t−1. A test is a vector polynomial P(z) of degree <d with coordinates in R_t^D, R_t=O/pi^t. The single wedge at node i contributes q^(−2(t−v(P(lambda_i)))), where v is the minimum entry valuation capped at t: for m<=3 the sole possible nonzero alternating Smith block has this valuation. The r_i wedge copies multiply the exponents. The tests divisible by pi contribute exactly S_(t−1), so the increment is the contribution of primitive coefficient polynomials.

For each set S of size at most d−1, let N_S be the number of nonzero residue vector polynomials with exact zero set S among the nodes. Explicitly
```
N_S = sum over T⊇S of (−1)^(|T|−|S|) [q^(D max(d−|T|,0))−1].
```
No nonzero residue polynomial can vanish at d nodes, and every set S of size <=d−1 occurs (multiply a nonzero constant vector by the product of its node factors). Given an exact residue polynomial, the evaluation vectors at the nodes in S are independent uniform in pi O^D. Indeed the corresponding partial evaluation map has a square Vandermonde minor whose determinant is a unit. All other node valuations are zero. Hence, with S_0=1,
```
S_t − S_(t−1) =
 q^(t(Dd−W)) sum_S (N_S/q^(Dd)) prod_(i in S) M(w_i,t)
M(w,t) = (1−q^(−D)) sum_(v=1)^(t−1) q^(wv−D(v−1)) + q^(wt−D(t−1)).
```
This follows by binning the geometric minimum valuation on pi O^D. The series for M converges to a positive finite limit when w<D; when w>D, it is asymptotic to a positive constant times q^((w−D)t). Equality is impossible because D is odd and w is even. Thus the increment divided by q^(At) tends to a positive finite constant, and summing proves the three alternatives. The proof retains node names and needs no independent-pair assumption.

## Small critical bank and a repair

Over Z_3 with three names and two jets, take nodes 0,1,2 and one plane per node. Here D=3, W=6, d=2 and A=0. There are 650 nonzero residue tests with no nodal zero and 26 with a zero at each particular node. M(2,t) tends to 13. So the worst relative error is asymptotic to (1664/729)t. Direct enumeration of the Fourier coefficients at depths 1 and 2 gives S_1=2081/729 and S_2=2654289/531441. Adding just one plane at any existing node makes A=−1 and bounds the density uniformly. Placing all four planes at two nodes with multiplicities (3,1) instead gives A=+1: the sparse node remains visible to a dual polynomial killing the heavy node.

## Archive transfers

* [Tournament Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/e4231d32991d103562ad0d18a5ff39e81190d598): retain the evaluation map before compressing a response; here separation modulo the uniformizer is exactly what makes the active rows independent.
* [Mod-five Pisano alias](https://github.com/eliottcassidy2000/math/commit/23a48d1eb8d0b37147c3810c882c56e15965b295): distinct integral recurrences can have identical residue coefficients. This is why the proof needs *residue* separation, rather than merely distinct named integral nodes.
* [Mondrian seam projection](https://github.com/eliottcassidy2000/math/commit/c6267194db41c706ec04cd440f95155a32a0f9e9): a vanished direction in a single response need not be absent from the coupled model. Here the full list of killed evaluation ports governs the density increase; they cannot be charged one at a time without checking the rank of the simultaneous constraints.

This does not treat collisions of residue eigenvalues, four or more marks (multiple Smith blocks), or the global absolute-shtuka height problem.
