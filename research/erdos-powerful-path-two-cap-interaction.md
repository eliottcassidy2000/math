# Two named prime caps on a path: the first genuine interaction

Combine the [one-cap ordered simplex law](https://github.com/eliottcassidy2000/math/blob/9ca5983205e0f4211f4ea3fbba7c34a393136e7b/research/erdos-powerful-dickman-first-loss-exposed-face.md) with the [paired Dickman correction](https://github.com/eliottcassidy2000/math/blob/c71d50be4abbe3a134fc4cfeaea3fa386e1fd087/research/erdos-powerful-dickman-second-cutoff-coefficient.md). On the path with 2d sites the free shares have law 0≤x₁≤…≤x_d≤1, the order statistics of d uniforms. Cap two left sites j<k at T^((1−δ)/2). Let F_j,F_k,F_jk denote their separate and joint retained fractions. Set c=d−j+1 and r=d−k+1 (so r<c). The *interaction* is
```
F_jk − F_j − F_k + 1
 = binom(d,c) (c+2−r)/[(c+1)(c+2)] · δ^(c+2) + O(δ^(c+3)).
```
Thus a pair does not first interact at the sum of its two marginal onset orders; it first interacts two orders after the larger of the two cap codimensions. For the last two left sites, c=2,r=1, the leading correction is binom(d,2)δ⁴/4.

## Proof

Put D_i=1−x_i. At sufficiently small δ the individual Dickman losses are 1{D_i≤δ} log((1−D_i)/(1−δ)). The interaction is exactly the expectation of their product. Since D_j≥D_k, its support is D_j≤δ, which is the event that at least c of d independent uniform deficits are below δ. Exactly c occur with probability binom(d,c)δ^c(1+O(δ)); the probability of more than c is O(δ^(c+1)). On the latter event the product is O(δ²). Conditional on exactly c, their scaled deficits are c independent uniforms on [0,1]; let U_r and U_c be the r-th and largest order statistics. Taylor expansion gives δ²(1−U_c)(1−U_r)+O(δ³), uniformly.

The largest has density c t^(c−1). Conditional on U_c=t, the remaining c−1 points are uniforms on [0,t], so E[U_r|U_c=t]=rt/c. It follows that
```
E[(1−U_c)(1−U_r)]
 = c ∫₀¹ t^(c−1)(1−t)(1−rt/c)dt
 = (c+2−r)/[(c+1)(c+2)].
```
This is a joint leading-constant statement for a named prime cutoff, not a pointwise bound on powerful parts.