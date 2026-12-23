# Fano-free cubic Gram fence for Andrica rough triprime cores

This strengthens [Erdős's exact quadratic spectral guard](https://github.com/eliottcassidy2000/math/commit/fdbeea115158b8a75dfcb76b4ccd7a4dd98027a1) by reading the third moment on actual incidence geometry. For a full-rank linear squarefree triprime incidence basis with maximum prime degree 3, the impossibility threshold grows from 0.367100977 log P to 0.370118554 log P. The numerical gain is modest, but the extremal scalar spectrum is now ruled out by a genuine arithmetic configuration, rather than an extra assumption on eigenvalues.

## 1. The actual Fano component cannot survive

Let B be a v by v matrix with columns the incidence vectors of distinct squarefree products of three marked primes, each lying in (P,P+H], H<=2 sqrt(P)+1. Assume linearity (distinct edges intersect in at most one prime), maximum row degree 3, and invertibility. Every column and row has precisely three ones by counting. Write z_i=log(q_i/P^(1/3)) and t_j=log(product_j/P), so B^T z=t and 0<t_j<=epsilon=log(1+H/P).

The graph of column intersections is 6-regular, with adjacency A and Gram G=B^T B=3I+A. A K7 component is an exact 7 by 7 incidence block: all seven columns meet in pairs, each of seven involved primes occurs three times, and no other column meets them. Its row Gram is 2I+J as well, because the rows have degree 3, linearity prevents a pair of rows occurring twice, and the pairs total 21. The block inverse is B^(-1)=B^T/2-J/6; each row has l1 norm 5/3. As a result all seven marked primes lie in the interval [P^(1/3)exp(-5epsilon/3), P^(1/3)exp(5epsilon/3)]. When 2P^(1/3)sinh(5epsilon/3)<2, even two distinct odd primes cannot fit. This inequality holds for all sufficiently large P by epsilon=O(P^(-1/2)). Therefore G's column graph has no K7 component in an actual large-P core.

## 2. Third Gram moment is strictly lower

Each vertex of the 6-regular graph has six neighbors. If all 15 neighbor-pairs were adjacent, it and its neighbors would form an isolated K7. Accordingly every vertex has at most 14 adjacent neighbor-pairs. Thus tr A^3<=28v and tr G^3=27v+9*6v+tr A^3<=109v, compared with 111v for the Fano block.

For a cofactor X obtained by deleting row i and column j, put m=v-1, delta=3-B_ij (2 or 3), and G'=X^T X. Its spectrum is contained in [0,9] from row and column sum bounds and tr G'=3m-delta. Squaring integer overlaps gives tr G'^2 >= sum column degrees squared + sum row degrees times (degree-1). With total deficit delta from degree 3 on each shore, integer inequalities (3-d)^2>=9-5d and (3-d)(2-d)>=6-4d give tr G'^2>=15m-9delta. Nonnegative entries and deletion imply tr G'^3<=tr G^3<=109(m+1). Hence
  sum (lambda-2)^2 (9-lambda) >= 2m-109-77delta.
The sum is nonnegative regardless, so use the positive part.

## 3. Exact spectral improvement

Let a=(3.5-log(9/2))/49 and g(lambda)=log 2+(lambda-2)/2-a(lambda-2)^2, the quadratic Hermite interpolant of log at 2 (double) and 9. For 0<lambda<=9 the integral representation of log (or its divided differences) gives
  g(lambda)-log(lambda)
   =(lambda-2)^2(9-lambda) integral_0^infinity dt/[(t+2)^2(t+9)(t+lambda)]
   >= b (lambda-2)^2(9-lambda),
where b=integral_0^infinity dt/[(t+2)^2(t+9)^2]
=(1/9-1/2+14a)/49=0.0037015247353505234.
The divided difference identity is obtained by substituting the integral of 1/(1+t)-1/(lambda+t); the third divided difference of -1/(lambda+t) is the reciprocal of the product of the four shifted nodes. The inequality is sharp pointwise in the limit lambda->9. A zero eigenvalue makes the determinant zero, handled separately.

Summing over the eigenvalues,
  |det X| <= 24^(m/7) exp[(-1/2+5a)delta/2 - (b/2) max(0,2m-109-77delta)].
In particular uniformly over all such cofactors, |det X|<=C beta^m where beta=24^(1/7) exp(-b)=1.5687924217955462, and for instance C=exp(b*340/2) suffices since delta<=3 and -1/2+5a<0.

This is a strict asymptotic improvement over the quadratic moment optimum because the trace polynomial vanishes on precisely the Fano eigenvalues 2 and 9; excluding the Fano component generates a positive extensive cost. Since det B is a nonzero integer, the infinity norm of (B^T)^(-1) is <=v C beta^(v-1). Applying this to t bounds the span in which all prime labels must lie by 2P^(1/3)sinh(epsilon v C beta^(v-1)). For each eta>0 this tends to zero if
  v <= (1/(6 log beta)-eta) log P.
The leading coefficient is 0.3701185537851068. This contradicts distinct odd prime labels and proves the stated conditional-on-core-shape exclusion. No theorem forcing a small linear degree-three full-rank core from a prime-free interval has yet been shown.

## 4. Checks and archive roots

Exact Bareiss calculation on 171 linear cubic circulant incidence boards B_ij=1[i-j in {0,1,s} mod v], 8<=v<=32, 3<=s<=min(10,v-2), six differences distinct, checked 3650 first-row cofactors; all satisfied the new inequality. All those full Gram third moments had tr G^3/v<=105 (stronger than the universal 109).

- [Actual shared-prime cube/Petersen seam](https://github.com/eliottcassidy2000/math/commit/bd65f112cde2a28c4d62c05eb0764a2ba3280dd8): the nonbipartite carrier is a literal parity-vs-rational-rank distinction in an actual prime-start interval.
- [Fano versus Petersen and marked odd page rank](https://github.com/eliottcassidy2000/math/commit/5e8ed31a73ae926875722f823a0e6ec5a0087244): Erdős's earlier inverse-height fence is what the improved cofactor estimates serve.
- [Switch second-moment geometry](../05-knowledge/results/spanning_switch_second_moment_geometry_20261205/README.md): higher moment geometry must be evaluated on the same incidence labels; a scalar extremum can have a forbidden graphical support.
- [Young level-sharp convolution tariff](hadamard-symmetric-young-level-sharp-convolution-tariff-20261223.md): the simultaneous multiplicative wedge discussion similarly separates low-moment agreement from the next genuinely new moment.
