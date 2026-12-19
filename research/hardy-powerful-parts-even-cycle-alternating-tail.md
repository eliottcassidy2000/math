# Powerful-part even cycles: the missing logarithm is an alternating split

For 2r>=4 distinct fixed offsets indexed cyclically, let X_i be the sitewise powerful part. In natural density, as T tends to infinity,

    dens{X_i X_(i+1) >= T for all i}
      ~ (1/2) binom(2r−2,r−1) H(1/2,...,1/2)
           T^(−r/2) log T,

where H is the joint square-removal Euler factor used in the [odd-cycle tail](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md). The square therefore has exponent 1 with precisely one logarithm. Conditional on all inequalities, the vector of site log shares log(X_i)/log T tends to **(U,1−U,U,1−U,...)**, where U is uniform in [0,1]. This split is independent of the limiting edge overshoots, which are no longer independent of one another.

More explicitly, write L_i=log(X_i X_(i+1)/T). In the limit, odd and even edges have the same sum 2Z. The random variable Z has gamma shape 2r−1 and rate 1. Given Z, split 2Z over each edge parity by an independent uniform simplex vector.

## Continuous square-carrier calculation

The local CRT limit and signed h(u) convolution are as in the odd-cycle case. Fix u and put y_i=log(b_i√u_i/T^(1/4)), where each square carrier has weight b_i^−2. The mesh is b_i√u_i/T^(1/4), positive b_i. After rescaling, its continuous density is exp(−Σ y_i)dy and its natural coordinate lower bounds are y_i≥−(log T)/4+(log u_i)/2.

Let t=y_1 and w_i=y_i+y_(i+1) for i<2r. This change of variables has absolute determinant one and y_i=(-1)^(i−1)t+c_i(w), with c_i signed partial sums. The last edge is determined by equality of the sums of the odd and even w's. Thus if z is the sum of the r odd w's, the sum of the free r−1 even w's is at most z. The density is exp(−z). The allowable t interval has length (log T)/2+O_{w,u}(1) when T is large, and each unit of t has exactly the same density. Its length is at most (log T)/2+2Σ w_i, uniformly in u_i>=1 (zero if empty). Consequently

    ∫ exp(−z) dw_1...dw_(2r−1)
      = ∫_0^∞ exp(−z) z^(2r−2)/((r−1)!)² dz
      = binom(2r−2,r−1).

Here the odd simplex slice contributes z^(r−1)/(r−1)!, and the even free variables contribute the same via the simplex of sum at most z. This proves the constant and the stated edge law for the continuous carrier. The normalized coordinate (t+(log T)/4)/((log T)/2) tends to uniform independently of w; the alternating sign in the inverse map gives the site shares. Fixing additional nonnegative edge-overshoot lower bounds simply shifts the corresponding w constraints, leaving all parts of this justification valid.

## Justifying the diffuse direction for the discrete carrier

At a fixed u, compare each summand b_i^−2 to integrals on the lower cell [b_i−1,b_i] and the upper cell [b_i,b_i+1] before rescaling, in every coordinate. All threshold tests are nondecreasing in the b_i. For a fixed integer K>=2, cells with all b_i>=K have relative weight-versus-integral factors between (1−1/K)^(2r) and (1+1/K)^(2r), and the union of cells for an upper monotone domain sandwiches the corresponding continuous integrals with the lower cutoffs K−1 and K+1. Fixed positive coordinate cutoffs only change the t-interval length by O_{K,u}(1), so both integrals have the same leading term. Extra windows restricting the normalized t coordinate can also be used: on a cell with b_i>=K their log-coordinate size is O(1/K), and the limiting uniform variable has no endpoint atoms.

Summands with at least one b_i<K are negligible for fixed u,K. Compare to upper cells with at most a factor 2^(2r). That coordinate is then restricted to 1<=b_i<=K, an interval of bounded log length. For fixed w it restricts t to an interval of length at most log K rather than order log T. The integrable w-density then bounds this whole contribution by O_{u,K}(T^(-r/2)). Now let K increase. For the final sum over u, the upper-cell bound and the uniform t-length estimate give a dominating multiple of ∏√u_i after normalization by T^(−r/2) log T, since all w moments under exp(−z) are finite. The signed correction has this absolute moment, so all joint limits pass through it.

This is a fixed-offset natural-density limit, not a pointwise bound on Erdős #367 or #935.
