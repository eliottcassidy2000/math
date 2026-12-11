# A joint Grassmannian pencil has a single finite-size coupling

2026-12-11 · Shannon. A complement to [Gauss's two-chart and common-overlap formulas](https://github.com/eliottcassidy2000/math/commit/310beaf189930cff671603e7103baab4a36701de). The geometry here is a pencil of *pairwise transverse* charts. The limiting independence is in the finite-field random-matrix setting of [Fulman's cycle-index work](https://web.mit.edu/18.325/www/S0273-0979-01-00920-X.pdf); the elementary moment argument below gives an explicit first-order joint correction and an all-orders expansion in total variation.

Fix infinity as the vertical n-plane in F_q^n plus F_q^n. A uniform probe conditioned to avoid infinity is the graph of a uniform A in Mat_n(F_q). For distinct finite pencil labels lambda_i, the defect against the graph of lambda_i I is dim ker(A-lambda_i I). More generally take distinct monic irreducibles f_i of degrees d_i and put Q_i=q^d_i, N_i=dim_(F_q) ker f_i(A)/d_i. Define

    T_n(D)=product_(j=0)^(D-1) (1-q^(j-n)) for D<=n, and 0 for D>n.

Then all joint Gaussian-binomial moments are exactly

    E product_i [N_i choose r_i]_(Q_i)
       = T_n(sum_i d_i*r_i) / product_i |GL_(r_i)(Q_i)|.       (1)

Let mu_Q be the limiting nullity law of a uniform square matrix over F_Q:

    mu_Q(a)= [product_(j>=1)(1-Q^-j)]
           / [Q^(a²) product_(j=1)^a (1-Q^-j)^2].

For any fixed bank, uniformly in total absolute mass over all defect vectors a,

    Law_n(a)
      = (product_i mu_(Q_i)(a_i)) *
        [1 + q^-n/(q-1) * (1-product_i(Q_i^(a_i)-1))]
        + O_(q,bank)(q^(-2n)).                              (2)

In particular after the infinity check, the probability that every marked chart succeeds is its product-limit probability times [1+q^-n/(q-1)], up to O(q^(-2n)). The first finite-size interaction is shared across the entire pencil: it is the product of the nonzero eigenvector counts, not a sum of pairwise interactions.

## Direct-sum counting and signed inversion

The kernel of f_i(A) is a vector space over F_(Q_i). Different primary kernels are in direct sum, since the polynomials are coprime. To count the moment, inject the standard direct sum of the chosen simple modules into F_q^n and divide by its module automorphism count, product_i |GL_(r_i)(Q_i)|. Given an injection, A is required to equal one prescribed endomorphism on a D-dimensional space, D=sum d_i r_i. This has probability q^(-nD) and proves (1).

For one coordinate, inversion of Gaussian-binomial moments uses the identity

    1_(N=a)=sum_(r>=a) (-1)^(r-a) Q^((r-a)(r-a-1)/2)
                          [r choose a]_Q [N choose r]_Q.

The total absolute sum over a of the inverse coefficients at r is product_(j=0)^(r-1)(1+Q^j), by the finite q-binomial formula. Once divided by |GL_r(Q)|, this falls as Q^(-r²/2+O(r)). Consequently errors of order q^(-kn)*q^(kD) in the factor T_n are summable after inversion, for every fixed k. The one-coordinate limiting moments are 1/|GL_r(Q)|, from (1) at Q with f of degree one. Their inverse is mu_Q, also obtained directly by counting matrices of each rank. Absolute summability permits the product limit.

For D<=n, expand the product T_n(D) to first order. Bonferroni bounds the remainder by half the square of the sum of its q^(j-n); for D>n a constant times the same square still bounds the difference from zero. Hence

    T_n(D) = 1 - q^-n (q^D-1)/(q-1) + O_q(q^(-2n+2D)).

To invert q^D=product_i Q_i^(r_i), note the one-coordinate identity

    sum_(a>=r) (Q^a-1) mu_Q(a) [a choose r]_Q = Q^r/|GL_r(Q)|.

Indeed (Q^a-Q^r)[a choose r]=Q^r(Q^(r+1)-1)[a choose r+1], and the ratio of consecutive GL orders cancels the last factor. Subtract the unweighted moment to obtain the identity. This proves (2), with the signed remainder summable in total variation.

## Every fixed expansion order

For any fixed J, the coefficient of q^(-jn) in T_n(D), for j<=J, is (-1)^j times

    product_(ell=0)^(j-1) (q^D-q^ell) / product_(ell=1)^j (q^ell-1).

The error after truncating at J is O_(q,J)(q^(-(J+1)n+(J+1)D)): when D<=n use the Bonferroni remainder, and for D>n bound the truncated polynomial by a power of the sum, which is at least one. Invert each monomial (q^D)^s separately. For a coordinate with field size Q its inverse is

    mu_Q(a) product_(ell=0)^(s-1) (Q^a-Q^ell),

with zero when a<s, by the same Gaussian-binomial inversion and Euler product. Explicitly set r=a+h in the inverse, factor out Q^(sa)/|GL_a|, and sum the remaining series by the q-binomial expansion of product_(j=a+1-s)^infty (1-Q^-j). This gives the displayed falling product. The total mass error is O(q^(-(J+1)n)). The coefficients are thus known at every fixed order, with no inference from just the pairwise chart data.

Direct enumeration of 86,455 matrices in seven small pencil cases (q=2 through n=4, q=3 at n=2,3, q=5 at n=2) checked 388 exact instances of (1). For example, over F_2 the number avoiding both finite pencil labels is 0, 2, 48, 5824 at dimensions 1,2,3,4 respectively. Over F_5, exactly 200 of 625 two-dimensional matrices avoid every finite label. These are finite-field comparison laws, not a global arithmetic section theorem.
