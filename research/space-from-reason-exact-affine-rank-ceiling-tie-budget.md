# Exact tie cost of certifying an affine rank ceiling

Extend the [finite dimension asymmetry](https://github.com/eliottcassidy2000/math/blob/27aca6e2abc3046dbb6b1b2aad3520658c3175bf/research/space-from-reason-finite-dimension-certificates-rational-tie-kernel.md) and Euler's observation that finite strict comparisons do not restrict the *maximum* attainable PSD rank. A precise rank-ceiling budget follows, directly in the dyadic-share comparison syntax of [Space From Reason Alone](https://hexagonmath.org/pdf/2612.05419v1).

Suppose a realizable finite comparison record is on n distinct labels and certifies affine dimension at most d, with a rank-d realization. Put r=n-1-d. Then at least r ties are necessary, no matter how many strict comparisons are available. Equality is possible **if and only if** the affine kernel is rational and the r ties directly span the kernel via coincidences. More precisely, if a record with exactly r ties achieves this rank ceiling, every recorded tie must compare two zero-length displacements, not just two equal nonzero distances.

## Proof: two signed lifts for each tie

Work on the n-1-dimensional zero-sum coefficient space W of affine displacements. Each tie has the form Q(v_j)=Q(w_j), where v_j and w_j are rational (dyadic) lists of sum zero. Let G be one actual feasible centered positive semidefinite matrix. For any signs epsilon_j in {+1,-1}, take the rational subspace

    K_epsilon = span{ v_j - epsilon_j w_j : j=1,...,m }.

Let H_epsilon be the positive semidefinite orthogonal projection with kernel exactly K_epsilon. It satisfies all ties: projection maps v_j to epsilon_j times the image of w_j, so the squared lengths agree. It may collapse individual points, but G+tH_epsilon, for sufficiently small t>0, preserves every strict comparison of the given finite record and all individual separations, as well as all ties. Its kernel is exactly ker G intersect K_epsilon. In particular the maximum rank compatible with the record is at least n-1-m. This yields m>=r.

Now assume m=r. The rank ceiling forces ker G intersect K_epsilon to have dimension at least r, while K_epsilon has dimension at most r. Since G has rank d, ker G has dimension r. Consequently K_epsilon=ker G for *each* sign choice. Fix a tie j and independently use both signs. Both v_j-w_j and v_j+w_j belong to ker G, so v_j,w_j do also. Every comparison tie is therefore a zero-to-zero equality. Moreover ker G has a rational basis given by the m differences, proving rationality.

Conversely if a rank-d configuration has rational affine kernel, choose a rational basis of r integral primitive affine relations. Encode each via two distinct dyadic collections A_j,B_j with their difference proportional to the relation (use positive and negative coefficient masses padded by a common label). In our [affine receipt theorem](https://github.com/eliottcassidy2000/math/blob/ebaab2ac6e104aa8002df435e33e98dca2f1c0f9/research/space-from-reason-ordinal-dyadic-gram-depth.md), the single allowable tie between B_j and their midpoint at A_j forces their marks to coincide. No relation supported on only two distinct labels can be nonzero, so all these questions have permissible distinct representatives. Exactly r such ties force the kernel to contain those r independent directions. The true configuration itself satisfies the record. Thus the bound is attained, with total leaf-depth costs determined by the positive coefficient masses.

## Extra price of nonzero-distance comparisons

Even when m>r the same signed construction yields

    m-r >= max_epsilon dim span{ bar(v_j)-epsilon_j bar(w_j) },

where bars denote images in W/ker G. Indeed all K_epsilon must contain ker G whenever G has the maximal allowed rank: otherwise mixing with the projection would increase its rank. Thus dim K_epsilon>=r+dim image(K_epsilon), while dim K_epsilon<=m. In particular even one positive-distance tie forces at least r+1 ties to certify codimension r. Several independent positive projected comparisons give a larger overhead. The maximization is over choosing one of two columns per tie; it is a finite linear-transversal resource rather than an approximation to a metric. It may be sharp for some records but we do not claim universal sufficiency for this extra-price inequality.

For generic irrational affine kernels no finite rank-ceiling certificate exists at all, as the earlier algebraic-independence argument shows. At the opposite extreme, a rational named seam attains the optimal count exactly. This is a finite, exact avatar of the desired arithmetic-tensor comparison: an upper rank bound is enforced by actual equalities, and each extra unnamed direction costs an additional read. The Smith positive coefficient mass remains a separate price for implementing each equality by a dyadic construction.
