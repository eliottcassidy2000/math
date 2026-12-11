# The full-rank Rule 30 clock has exact Fibonacci and dyadic inverse norms

The [unimodular square chart](https://github.com/eliottcassidy2000/math/commit/297b152572b53b9e3365c7456fb737ef5dc80796) retains d=w−1 output bits and fixes the terminal right bit a. Write B for its binary support matrix and P for the stochastic matrix. Their inverse entries have an exact nearest-neighbor product, and their maximum absolute row sums are

    ||B^(-1)||_infty = F_(d+2),
    ||P^(-1)||_infty = 2^(d+1)−1,

for either terminal bit a. All entries in B^(-1) belong to {0,+1,−1}, and exactly 3^d entries are nonzero.

**Entry rule.** Index the inverse by left word u and right prefix v, with v_d=a. For each t, put e=1−v_(t+1). The local multiplier is 1[v_t=0 and u_t!=e] when v_t=0; it is +1 when v_t=1 and u_t=e, and −1 when v_t=1 and u_t!=e. The inverse entry is the product of these multipliers. Indeed the suffix block inverse reads the selected branch directly, and recovers the other branch by subtracting the selected row from the sum row. Iterating that rule proves the factorization, with one local coefficient per position. For fixed v, each zero determines its one admissible u coordinate and each one allows both, hence the total support count is sum_v 2^(number of ones in v)=3^d.

**Row-norm recurrences and maxima.** Read a fixed inverse row u backward from the terminal bit, keeping a pair (x_0,x_1) of unsigned path weights indexed by the next right bit. The always-available v_t=1 contributes x_0+x_1 to the new x_1. The zero v_t=0 is allowed iff u_t=v_(t+1), contributing x_(u_t) to the new x_0. For P^(-1)=B^(-1) diag(2^z(v)), give each such zero step weight 2 instead. At each position choose the larger x_(u_t) to maximize the final norm: the other coordinate is unchanged by that choice and the optimal remaining value is coordinatewise nondecreasing.

For B^(-1) the greatest pair obeys (x,y)->(max(x,y),x+y), from either (1,0) or (0,1); it gives the Fibonacci value. For P^(-1) it obeys (x,y)->(2max(x,y),x+y); after the first step it is (2,1), then (2^d,2^d−1). The smallest row norm for P^(-1) is one, obtained by always choosing the smaller coordinate (keeping the first coordinate zero after the first step).

**Distribution inversion is ill-conditioned.** For distributions propagated as rows, the maximum row sum is exactly the linear L¹ amplification on signed outputs. Even if the error must have total mass zero, take the difference of a largest- and a smallest-norm row's output coordinate vectors: the inverse L¹ ratio is at least (2^(d+1)−2)/2=2^d−1. Such directions are realizable as differences of sufficiently small perturbations of a strictly positive input prior, since P^(-1) preserves total mass. Thus full rational and odd-modulus rank does not give stable recovery from sampled output distributions. The Fibonacci code for individual histories, Fibonacci inverse support growth, and dyadic inverse sensitivity are three different observables.
