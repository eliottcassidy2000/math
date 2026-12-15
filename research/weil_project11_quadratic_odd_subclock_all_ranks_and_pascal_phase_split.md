# Quadratic and odd subclocks: all ranks, and an exact Pascal phase split

This extends the [two-plane census](https://github.com/eliottcassidy2000/math/blob/671781f46d46c3ae5e8fc9f6e4ef03c78bd2674d/research/project11-quadratic-odd-subclock-two-plane-exact-census.md). The carrier is a marked finite-field coefficient packet, not the integral pivot in the released Project 11 proof.

## Independent recovery, all ranks

Let K=F_q, H=F_(q²), J=F_(q^b), E=F_(q^(2b)), with b odd and at least three. For a nonzero K-subspace B of dimension r, write h=dim_H HB. Let C=(HB intersect JB)/B. There are just two rules:

- If B lies in a scalar J-line, then h=r and C=0.
- Otherwise JB=E and dim_K C=2h-r.

For the second rule the J-span of a nonzero B has rank one or two because E/J is quadratic. For the first rule rescale B into J. In the decomposition E=J+theta J with theta in H outside K, HB=B+theta B is a direct sum, and intersects J in B. In particular the exceptional branch is not singled out by H-rank alone.

Every h between ceil(r/2) and min(r,b) occurs. Choose H-independent u_1,...,u_h and form B from all u_i plus theta u_i for the first r-h indices. When h<r this cannot be an exceptional packet. When h=r>=2, a nonexceptional B can also be obtained: take u_1=1,u_2 outside H union J and extend to an H-basis as far as needed. Thus the nonexceptional surplus values are exactly 2h-r in that range for r>=2. If r=1 every B is exceptional.

## Exact census

Write [n,k]_Q for the Gaussian coefficient over F_Q, interpreted as zero outside 0<=k<=n. The count with H-span dimension h is
```
[b,h]_(q²) * sum_(j=0)^h (-1)^(h-j) (q²)^binom(h-j,2) [h,j]_(q²) [2j,r]_q.
```
Indeed, fixing the H-span, count r-subspaces in its H-subspaces, then invert on the H-subspace lattice. Move exactly
```
(q^b+1) [b,r]_q
```
from bucket h=r, surplus r, into surplus zero. Scalar J-lines partition E minus zero so no nonzero packet is moved twice.

The smallest odd-degree binary case with r=3 gives:
```
dim_K HB   dim_K JB   surplus   multiplicity
    4          6         1         315
    6          6         3        1071
    6          3         0           9
```
For replay, take F_64 with modulus x^6+x+1: enumerate 3-spaces by starting with {0} and repeatedly adjoining a vector outside the current space and deduplicating the resulting sorted point sets. Span all products of each space with fixed elements of x↦x^4, respectively x↦x^8. The replay enumerates 1,395 spaces and gives the displayed joint dimensions and surplus. This matches the three populations in the [degree-six bad-triple audit](https://github.com/eliottcassidy2000/math/blob/8e2cc7e7fc95aaad06ce484ade90a878f0851a2b/research/project11_degree_six_rank_three_binary_frobenius_complete_census.md): an all-even or all-odd triple is dependent precisely when h=2 by the Moore criterion, and the scalar cubic family is precisely the exceptional branch. The plane rule “never one” therefore fails immediately at rank three. Pooling the underlying phase rows rather than intersecting the separately derived spaces is a different experiment.

## Actual Gilbreath parity: when an extra depth gives a genuinely new phase

In any absolute-difference array, including the one on consecutive primes, mod 2 each row is the previous row acted on by D=1+z, with z the one-place shift on finite-support linear read functionals. On nonnegative addresses, a bank reading the even anchors at depth d has row span A=D^d R with R=F_2[z²]. Comparing against the even-anchor bank at depth d+s gives B'=D^(d+s) R. Write s=2k or 2k+1.

- For even s, B' is contained in A. It adds no independent observable, and A/B' has dimension k over F_2.
- For odd s, the intersection is zero. Together the banks miss exactly k independent functionals relative to the full depth-d bank; the quotient is explicitly F_2[t]/((1+t)^k) with t=z².
- In particular s=1 is an invertible two-channel phase split, not a redundant repeated read: the missing odd anchor is the XOR of the even anchor at depth d and its depth-(d+1) read at the same address.

To see it, cancel D^d in the polynomial domain and use the free R-basis 1,z. Since D²=1+t, the second bank is generated over R by (1+t)^k in the even case or by (1+t)^k(1+z) in the odd case. Quotienting by the first bank kills the 1 coordinate, leaving exactly the stated residual. This is a result about finite linear combinations of read functionals, not a claim of statistical independence of their values on primes. In particular it does not bound prime gaps or parity runs.

## Archive checks and next move

The [period-four hidden ribbon](https://github.com/eliottcassidy2000/math/blob/167488e7056c89dca974d8bea985cba2865dfb37/research/gilbreath_cap_two_period_four_full_rank_phase_alias.md) has a constrained seed and genuine aliasing; do not use its rank count on an unconstrained full row. The [coprime Frobenius grid](https://github.com/eliottcassidy2000/math/blob/2689a83306b8571e1bc69fb45874bce01a980039/research/project11_coprime_frobenius_grid_exact_erasure_and_affine_ratio_test.md) preserves named axes; here the tested mark is the common subspace modulo B. The [ordered omissions in Erdős #25](https://github.com/eliottcassidy2000/math/blob/0e9c833fcb5f7838d88fabbbc664c4b098fbfc4f/research/fermat_erdos25_ordered_omission_product_lift_20261213.md) likewise require pooling on the same coarse face, not counting all fine lifts as independent. A next test is finite-window endpoint loss for the two Pascal banks with nonmatching truncations, before trying to transfer any ranks to integer carry walls.
