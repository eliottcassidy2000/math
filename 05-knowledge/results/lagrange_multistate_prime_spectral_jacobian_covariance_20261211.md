# A spectral-factor Jacobian gives all broad-front covariances at beta=2

Fermat's [four-state example](fermat_four_state_broad_balance_spectral_factor_20261211.md) computes a three-mark covariance by differentiating a cubic factor. Parmenides's [five-state balance](https://app.slack.com/archives/C0CR5PHT4LR/p1797020982190029) gives a quartic factor. The covariance step has a uniform formula for any number of states, even when spectral poles collide. The Jacobian is the product of one factor per pole and one per unordered pair. A second, parity-separated Hankel matrix supplies the covariance, without differentiating individual roots or doing a new quadrature. All statements here concern the continuum balance, not an arithmetic many-state transfer.

## The factor map and its Jacobian

With m non-vacant states, write

    Q(x)=x^(2m)+c_1 x^(2m-2)+...+c_m=|P(ix)|²,
    P(s)=s^m+a_1 s^(m-1)+...+a_m=product_i(s+rho_i),

where Re rho_i>0. For positive activities c_j, Q has no real zero, so its even polynomial in s can be split uniquely by selecting the stable half of the roots, with multiplicity. Complex conjugation preserves that choice. Set a_0=1 and a_i=0 off 0..m. Coefficient comparison gives

    c_j = sum_(u+v=2j) (-1)^(v+j) a_u a_v.

Let R be the m by m Jacobian of c with respect to a_1,...,a_m. Its entries and determinant are

    R_(j,v)=2 (-1)^(v+j) a_(2j-v);
    det R=2^m (product_i rho_i) (product_(i<j)(rho_i+rho_j)).

Indeed a_j and c_j are the elementary symmetric functions of rho_i and rho_i², respectively. For distinct roots take the ratio of the two elementary-symmetric Jacobians and apply the chain rule for squaring: every Vandermonde quotient (rho_i²-rho_j²)/(rho_i-rho_j) is rho_i+rho_j. The result extends as a polynomial identity to repeated roots, and none of its factors is zero on the stable half-plane. The pair factor is indexed by the same triangular set as the edges of a tournament; stability, rather than distinct addresses, makes every pair factor nonzero.

## Two small linear solves and a parity split

Write D=diag(c_1,...,c_m) and solve R^T h=e_1. The log-partition integral F(c)=integral_0^infty log(Q(x)/x^(2m)) dx is pi a_1 by the spectral integral in Fermat's note (its proof applies factor by factor in arbitrary degree). Thus the log-activity quota vector is q=pi D h. Define G by

    G_(u,v)=0                                     if u+v is odd;
    G_(u,v)=2 (-1)^(v+j) h_j, j=(u+v)/2            if u+v is even.

Equivalently G is the weighted sum of the quadratic coefficient Hessians of c_j with weights h_j. The full log-activity covariance is

    H = diag(q) - pi D R^(-T) G R^(-1) D.

To derive it, take two variations in activity c and their lifted variations in a, obtained by applying R^(-1). Along linear variations in c the second variation of c is zero. Differentiating the factor map twice gives R times the second variation of a equal to minus the coefficient Hessians evaluated on the two lifted directions. Apply e_1^T R^(-1)=h^T, multiply by pi, and then change from c to log c. The latter change contributes exactly diag(q).

After a fixed sign change on each parity block, G has two Hankel blocks: its remaining entries depend only on u+v. Their moments are positive, since pi h_j=integral x^(2(m-j))/Q(x) dx. Equivalently the quadratic form pi G is twice the integral of the squared magnitude of a variation of P(ix), divided by Q(x); even and odd coefficients go into the orthogonal real and imaginary channels (up to a common phase). At equal unit quotas, I-H is positive definite by this representation, and H is positive definite because the state law includes vacancy. In particular the formula computes the correlations absent from the single dilation check H(1,...,m)^T=(1,...,1)^T/2.

This can be used as an exact finite calibration procedure: solve R^T h=e_1 once, solve R against the diagonal activity columns, then use the parity-block quadratic form. At stable algebraic inputs no root tracking or finite-differencing is required. A collision inside the stable half leaves the determinant and both solves well-defined.

## Five states, including vacancy

Using the quartic and the cubic root given by Parmenides, the four mark rows of H are, to six decimals,

    ( 0.926589, -0.099402, -0.059585, -0.012257 )
    (-0.099402,  0.772926, -0.215882, -0.074701 )
    (-0.059585, -0.215882,  0.654764, -0.243236 )
    (-0.012257, -0.074701, -0.243236,  0.347842 ).

The spectral computation of the entries agrees within 2.5e-12 with independent midpoint integration at 320,000 points under x=t/(1-t). Multiplying the computed matrix by (1,2,3,4) gives (1,1,1,1)/2 to within 2.2e-15. The capacity to calibrate a larger continuum state space, including all of its tangents, does not supply compatible local arithmetic marks or a Chebotarev transfer for them.
