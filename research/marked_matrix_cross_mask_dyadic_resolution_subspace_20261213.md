# The algebraic triangle has a different resolution exponent across dyadic masks

The [same-mask Pell resolution](https://github.com/eliottcassidy2000/math/commit/df2f9713ebc204e7cd3e876223e6b64718f70b4b) is order 1/T on exponent depth T. The [universal algebraic triangle](marked_matrix_universal_algebraic_scalene_inverse_20261213.md) has a worse but sharp *exponent* for cross-mask reads, when total kept area is not supplied.

Assume S,j,u,v are powers of two with their nonnegative exponents at most T. The minimum nonzero separation of two valid atoms from possibly different masks is T^(-2+o(1)). More explicitly, for each epsilon>0 it lies between c_epsilon*T^(-2-epsilon) and C*T^(-2). There is also an effective elementary lower bound c*T^(-3).

## Lower bounds

The difference of two distinct atoms is

    (10c + sqrt(2)*a + sqrt(3)*b)/10

for integers a,b,c of magnitude O(T). A nonzero element in Q(sqrt 2,sqrt 3) has integral norm of magnitude at least one after multiplying by 10. The three other conjugates have magnitude O(T), giving the effective T^(-3) bound. The algebraic linear-form corollary of [Schmidt's Subspace Theorem](https://www.sciencedirect.com/science/article/pii/0022314X71900011) improves the exponent to 2+epsilon, because 1,sqrt(2)/10,sqrt(3)/10 are linearly independent over Q. This does not assert an effective uniform constant at exponent two.

## The Dirichlet upper bound is physically realizable

Take the (L+1)^2 fractional parts (sqrt(2)*a+sqrt(3)*b)/10 for 0<=a,b<=L. Two neighboring points on the unit circle are within 1/(L+1)^2. Their difference supplies a,b with |a|,|b|<=L and a c of size O(L); the difference is nonzero by independence. Take L=floor(T/4).

Realize that difference at j=1 on both sides. Choose row exponents max(-a,0) and max(a,0) in the two distinguished blocks, and column exponents analogously for b. Give the masks total area exponents 2L+max(c,0) and 2L+max(-c,0). All exponents fit within T, and in each mask the distinguished block fits inside its assigned area. Fill the rest of that area with size 1-by-1 blocks. The two distinguished atoms give exactly the approximating linear form, not merely a formal vector in a logarithmic lattice.

Thus one address coordinate known in advance can change the separation from 1/T to the genuinely two-dimensional approximation exponent 2. The result concerns supplied atom locations; inverse stability for the full spectral curve with noisy samples is further work.
