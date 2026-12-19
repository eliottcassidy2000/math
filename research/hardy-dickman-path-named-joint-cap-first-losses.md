# Joint first losses under named prime caps on a matched path

On the path with 2d vertices, fix the perfect matching orientation so that the limiting optimal log shares are (x_i,1−x_i), with 0<=x_1<=...<=x_d<=1. Under the [Dickman face law](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md), the x_i are sorted independent uniform points, and the largest-prime cap outcomes of distinct vertices are independent conditional on this face position. Use the same named cap T^((1−δ)/2) at the sites of interest. The [single-site first-loss law](https://github.com/eliottcassidy2000/math/blob/9ca5983205e0f4211f4ea3fbba7c34a393136e7b/research/erdos-powerful-dickman-first-loss-exposed-face.md) extends to all simultaneous failures, with explicit coefficients.

## All named sites on one shore

Mark a nonempty subset J of left-shore indices. Let j=min J, c=d−j+1, m=|J|, and list the ranks r_1<...<r_m in the upper cap, where r=i−j+1 for i∈J. The probability that **every named site fails its cap**, in the tail-limit experiment, is

    binom(d,c) · [ ∏_(a=1)^m (r_a+a−1)/(c+a) ] · δ^(c+m)
      + O(δ^(c+m+1)).

At d=3, the left sites 2 and 3 fail together with probability (3/4)δ⁴+O(δ⁵). Their individual losses start at δ³ and (3/2)δ², respectively, so multiplying the marginal probabilities gives the wrong exponent.

## Two shores

For right-shore marks use reversed indices i→d+1−i, then compute c_R and their ranks in the same way. Let c_L,c_R be the two required cap sizes and m_L,m_R the number of marks. If c_L+c_R>d, simultaneous failures are impossible for δ<1/2. Otherwise replace binom(d,c) by the multinomial

    d!/[c_L! c_R! (d−c_L−c_R)!]

and multiply the two corresponding rank products. The exponent is c_L+c_R+m_L+m_R. Empty groups contribute c=m=0 and product 1. On the 6-vertex path, the most extreme left and right sites both fail with probability (3/2)δ⁴+O(δ⁵), smaller than the product of the two leading single-site probabilities (9/4)δ⁴.

## Proof

A left site can fail only if its share exceeds 1−δ. The event that exactly c of the d independent uniform points fall in this strip has probability binom(d,c)δ^c(1−δ)^(d−c). They then become independent sorted Uniform[0,1] points U_(1),...,U_(c) after affine rescaling. On a marked share 1−δ+δU, the failure probability is

    1−ρ((1−δ+δU)/(1−δ)) = δU+O(δ²),

uniformly in U, by the first Dickman interval. Conditional independence multiplies these probabilities. Events having more cap points contribute one higher power, so the coefficient is the mean of a product of uniform order statistics. For increasing ranks the successive ratios U_(r_a)/U_(r_(a+1)) are independent beta variables, ending with U_(r_m) itself; raising these ratios to multiplicities 1,...,m and multiplying their beta moments telescopes to ∏(r_a+a−1)/(c+a). Equivalently it follows by iterated integration on the sorted simplex. For both shores the two end caps are disjoint and their conditional point sets are independent, giving exactly the multinomial and product factors above.

These are simultaneous cap-failure coefficients in a fixed-pattern leading-density limit, not pointwise powerful-part bounds.
