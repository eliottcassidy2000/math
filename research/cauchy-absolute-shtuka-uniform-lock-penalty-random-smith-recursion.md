# Exact random Smith recursion for the uniform lock penalty

The [residual-graph law](https://github.com/eliottcassidy2000/math/blob/b0fcba609a271872c4a6a5c47c207f1ba9ae0340/research/absolute-shtuka-nested-lattice-completion-obstruction-module.md) describes the additional lattice index after a first completion has been locked. For uniform blocks the full distribution is explicit, even for a nonzero residual center: extract the deterministic low Smith pivots, then use the ordinary finite-field rank distribution on successively smaller matrices.

Let R be a DVR of residue size q. The deep quotient is (R/π^a)^r and the later weak projection is π^bR^s. A uniform first completion makes the residual matrix
```
A = C + π^b X  mod π^a,
```
with X a uniform independent matrix over R/π^(a−b) when 0<=b<a. The additional length is length im A. If b>=a, A is deterministic and no probability calculation is needed.

## Strip the deterministic pivots

Let d_1,...,d_k<b be the nonzero Smith pivot valuations of C mod π^b (take k=0 if b=0). Then the distribution of the additional length is
```
sum_(i=1)^k (a−d_i) + length im U,
```
where U is a **uniform** (r−k) by (s−k) matrix over R/π^(a−b). In the complete Smith profile of A the remaining finite valuations are b plus those of U. In particular the entire random correction depends on C only through its truncated Smith profile; there are no residual correlations among the higher digits in this uniform-block case.

To see this, use invertible row and column transformations to make C diagonal modulo π^b. The entire coset remains uniform. Lift the first k pivot rows and columns to a square block T=D+π^b X_11 where D=diag(π^d_i). Its Smith valuations remain d_i, since T=D(I+π^b D^(-1)X_11) and the second factor is unimodular. The off-diagonal blocks are π^b X_12 and π^b X_21. Both elimination operations using T^(-1) are integral because d_i<b. The Schur complement is π^b times
```
X_22 − π^b X_21 T^(-1) X_12.
```
Conditional on all the other blocks, the expression is a translate of the uniform X_22 over the same quotient, so is uniform. Its valuations are at least b before the division, and thus cannot mix with the deterministic pivots.

## Finite recursion for the exact distribution

Let F_(u,v,h)(z) be the probability generating polynomial for the image length of a uniform u by v matrix over R/π^h. It equals 1 for h=0 or either dimension zero. Otherwise
```
F_(u,v,h)(z) = sum_d P_(u,v)(d) z^(hd) F_(u−d,v−d,h−1)(z),
P_(u,v)(d) =
  [product_(i=0)^(d−1) (q^u−q^i)(q^v−q^i)/(q^d−q^i)] / q^(uv).
```
Here d is rank after reduction modulo π. The probability counts a full-rank u-by-d matrix times a full-rank d-by-v matrix, modulo changes of the shared basis. Condition on the actual residue matrix and eliminate its unit pivots. The lower block after division by π is again uniform by the same Schur-complement argument. This proves the recursion and yields all partial-upgrade Smith lengths as well as the scalar penalty.

For q=2, a=3, b=1 and C=diag(1,0) in rank two, exactly one unit pivot is forced. The remaining random entry is uniform modulo 4. Thus the additional length is 3,4,5 with probabilities 1/4,1/4,1/2. This count is for uniform completions of ordinary lattice flags, not for Frobenius-invariant completions or nonuniform named constraints.
