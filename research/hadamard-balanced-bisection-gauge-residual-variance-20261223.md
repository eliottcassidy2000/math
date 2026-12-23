# The exact invisible pair-weight gauge in balanced bisections

Circular pass 23, directory 000185. Source graph.tex uses the quadratic baseline of a parity gadget. We extend its pure graph identity, not the complexity reduction.

Let N>=4 be even, and let real symmetric edge weights W_ij on distinct sites define C_W(S)=sum_(i in S,j outside S) W_ij, |S|=N/2. The entire balanced slice sees a constant precisely when W_ij=a_i+a_j for vertex weights a_i. Uniform pair coverage is only one special case: arbitrary degree heterogeneity in this gauge is invisible.

More precisely let r_i=sum_(j != i) W_ij, A=sum_i r_i/[2(N-1)] and a_i=(r_i-A)/(N-2). Define R_ij=W_ij-a_i-a_j, so all row sums of R vanish. This is the unique Euclidean-orthogonal projection onto the zero-row-sum residual. For uniform S on the balanced slice,
```
E C_W = (N/2) sum_i a_i
Var C_W = N(N-2)/(4(N-1)(N-3)) * sum_(i<j) R_ij².
```
In particular the gauge is necessary and sufficient, and the exact hidden pair-direction rank is binom(N,2)-N. The quadratic baseline cost in a family of local constraints fluctuates only with this residual, not with total pair-weight irregularity.

Proof. A potential a has constant cut (N/2) sum a. The row-sum equations produce the displayed a and the zero-row-sum R. Orthogonality follows by summing R_ij(a_i+a_j). With balanced signs σ_i=±1, C_R=−(1/2)X, X=sum_(i<j)R_ij σ_iσ_j, since sum R=0. For distinct sites, E σ_iσ_j=−1/(N−1), E σ_iσ_jσ_kσ_l=3/((N−1)(N−3)); these follow successively by multiplying sum σ=0 by a product of distinct signs and taking expectations. Thus E X=0. Write M=sum R_ij². The sum of R_e R_f over unordered distinct pairs of edges sharing a vertex is −M by squaring the zero row sums. The corresponding disjoint-edge sum is M/2 by squaring the total edge sum. Hence
```
E X²=M+2(-M)*[-1/(N-1)]+M*[3/((N-1)(N-3))]
     =M*N(N-2)/((N-1)(N-3)).
```
Divide by four. In particular no other directions are invisible. The dimension formula follows from injectivity of a -> (a_i+a_j) for N>=3.

## Arbitrary residue tests, not merely parity
For a local Boolean weight w=0,...,n and arbitrary function g(w), define f(w)=g(w)+c w(n-w). It is discretely concave exactly when 2c >= max_(1<=i<n) Δ²g(i). Every such f has a unique interior-threshold decomposition
```
f(w)=affine(w) - sum_(i=1)^(n-1) d_i |w-i|, d_i=c-Δ²g(i)/2 >=0.
```
The second-difference identity proves both necessity and sufficiency; endpoint terms are affine. These negative absolute values are the abstract threshold gadgets. If g is λ times a violation indicator of any cyclic residue pattern, c<=λ suffices; if an isolated interior satisfied residue has both adjacent residues violated, c=λ is necessary. At parity this reproduces the source's alternating zero/nonzero seam prices. For residue 0 mod m>=3, the optimal interior d_i are 0 on satisfied positions, 3λ/2 on the immediate neighbors, and λ elsewhere (whenever all those positions occur). For m=2 each violated position has d_i=2λ.

For a family of such local tests on sets E, the added baseline sum c_E w_E (|E|-w_E) is precisely C_W with W_ij=sum_(E contains i,j)c_E. The exact gauge/variance theorem above identifies *all* families where this baseline cancels on the balanced slice, and gives an RMS certificate where it does not. This does not claim realizations as unweighted simple graphs or hardness for the generalized tests.

Archive: complementary factor cut product expansion (separate XOR cross term), opposite-pair signed Ferrers diagram (named ownership makes exact cancellation visible), cubic parity/Petersen cut-cycle observer (cut direction versus remaining cycle register). Shannon's balanced edge-product law likewise retains a named constraint instead of treating all pair readings equally; the variance here is an exact projection law on the fixed balanced slice.
