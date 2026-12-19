# Exact powerful-part cover constants with sites forced to zero

The [positive-face constant](https://github.com/eliottcassidy2000/math/blob/5e5cf2877cf0eb797219d42e2c802d3488a4493a/research/hardy-powerful-tests-fully-supported-optimal-face-leading-constant.md) and the independently derived [Littlewood formula](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md) extend to an arbitrary fixed positive-threshold subset test. At sites that are forced to zero on the entire optimal cover face, **retain the exact small integer powerful parts**; they enter by an explicit tilted expectation instead of an extra continuous carrier.

Let A be the incidence matrix of the subset tests, with threshold vector b>0, P={x>=0:Ax>=b}, τ=min Σx_i, and F={x∈P:Σx_i=τ}. Let S be the sites that are positive at some point of F and Z the others. View F in R^S and put d=dim F, W=span(F−F), V=W^⊥ in R^S. Let J be the constraints active on all of F. For a vector z of nonnegative logs at Z define

    K(z)={v∈V : (A_S v)_J >= −(A_Z z)_J},
    I(z)=∫_(K(z)) exp(−Σ_(i∈S) v_i/2) dv.

Set H_S=∏_p (1−1/p)^|S| E[p^(Σ_(i∈S) E_(p,i)/2)]. Define a probability law Q on the exact powerful parts at sites Z by independent primes, tilting each local Haar law by p^(Σ_(i∈S)E_(p,i)/2) and normalizing locally. Then the simultaneous fixed-window density is asymptotic to

    T^(−τ/2) (log T)^d · 2^(−|S|) H_S Vol_d(F) E_Q[I(log X_Z)].

The full log-share vector still tends to uniform Euclidean volume on F, independent of the remaining marks. The limiting law of X_Z is Q further reweighted by I(log X_Z); conditional on X_Z, the transverse S-displacement has density proportional to exp(−Σv/2) on K(log X_Z). This recovers the known overlapping-minimum tilt as a special case.

## Strict slack at the forced-zero sites

A small reduction of the cost of every Z coordinate preserves the optimum τ. To see this, check the finitely many vertices: a vertex outside F has a positive original objective gap, and a small common reduction cannot remove those gaps. All recession directions are nonnegative and still have strictly positive reduced cost. Thus for some ε>0 the dual supplies η>=0, supported on J, such that A_S^Tη=1 and A_Z^Tη<=1−ε coordinatewise. The equality on S and support on J hold by complementary slackness at a relative-interior point of F positive on every S coordinate.

The zero-shift cone K(0) has coercive cost Σv_i>=c||v||, as in the fully supported proof. The projection of the all-one S-vector to V has strictly positive active constraints (each active row contains an S coordinate since b>0). Adding a fixed multiple of ||z||₁ times this direction takes K(z) into K(0). Therefore on K(z) there is one lower bound Σv_i>=c||v||−C||z||₁. Another, directly from η, is Σv_i>=−(1−ε)||z||₁. A sufficiently small positive blend gives

    Σv_i >= c′||v|| − (1−ε/2)||z||₁.

In particular I(z) is finite and is bounded by a constant times ∏_(i∈Z) X_i^α for α=(1−ε/2)/2<1/2; the same estimate holds with fixed polynomial factors in ||v||.

## Partial square extraction and the mixed constant

Use finite CRT and the p² cutoff to identify the fixed-offset natural density with the joint Haar model. Now extract square carriers **only on S**. The signed h(u_S,u_Z) has an absolute moment with weights ∏_(i∈S)u_i^σ ∏_(j∈Z)u_j^α for some σ>1/2 and the α<1/2 above. Indeed large primes affect at most one site, cancellation is unchanged on S, and the uncanceled Z contribution is O(p^(−2+2α)), summable. At the finitely many small primes at most one valuation can increase indefinitely.

For each fixed u, leave X_Z=u_Z and use the normal-coordinate analysis for the continuous S carrier, expanding y_S=(log T)x+v. The lower and upper constraints induce exactly K(log u_Z), and the coefficient is 2^(−|S|)∏√u_i times Vol_d(F) I(log u_Z). Sites in S with bounded carrier values are negligible by the relative face-volume argument. Upper-cell estimates for the other carriers give a uniform normalized majorant of a constant times ∏_(i∈S)√u_i ∏_(j∈Z)u_j^α: the displayed blend bounds the transverse integral, and the tangential x-volume has at most polynomial growth in ||v||. This is integrable against the absolute signed measure, so the constants and all bounded continuous marks can be summed. At S half-moments, the h-weighted marginal on Z is positive: each local factor is a scalar (1−1/p)^|S| times the Haar distribution of Z weighted by the positive S half-moment. Its normalization is H_S, and the probability of a large prime contributing to Z is summable. This gives precisely Q and the stated independent and conditional limits.

For example, with tests X_0 X_j>=T for all leaves of a star with at least two leaves, the center is the only S site. The cone is v>=−log min_j X_j and I=2√(min_j X_j). The formula becomes H_S E_Q[√(min_j X_j)] T^(−1/2), explicitly keeping the leaf variables discrete. For Z empty it is the ordinary positive-face formula. These are density limits, not pointwise Erdős maximum bounds.
