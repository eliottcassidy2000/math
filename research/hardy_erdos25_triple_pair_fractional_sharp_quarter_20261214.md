# The sharp diffuse cap for fractional pair guards is one quarter

[Hadamard's finite inverse](https://github.com/eliottcassidy2000/math/blob/0149658db61d248260a5b16931811da0b48f3df7/research/hadamard_erdos25_exact_finite_fractional_diffuse_guard_bills_20261214.md) gave cap 1/28 for pairs on triple packets. The [direct vertex-potential argument](https://github.com/eliottcassidy2000/math/blob/d35d83967843e105ffbc3bfe966469d1318e2145/research/hardy_erdos25_triple_pair_fractional_one_sixth_20261214.md) raised it to 1/6 and found the four-weight obstruction above 1/4. The cap **1/4 is exact**. Riemann [independently found the same free-coordinate reduction](https://github.com/eliottcassidy2000/math/commit/728128e5a6affbb5e2a3887920e78394d99bbaae).

For positive weights w_i of sum s≤1 with max w_i≤s/4, the minimum fractional bill is e_2(w)/3, even if singleton guards are permitted. The singleton reduction and constant one-third pair cover are unchanged. To certify optimality it suffices to find nonnegative triple prices whose pair marginals are w_i w_j. Scale to s=1.

**Reduce any dual test to at most two interior weights.** By finite cone duality, the necessary and sufficient test is Σ_(i<j) a_ij x_i x_j≥0 for every real edge array a having a_ij+a_ik+a_jk≥0 on every triangle. Fix such an array and minimize its quadratic on the capped simplex Σx_i=1, 0≤x_i≤1/4. Among minimizers use one with the fewest coordinates strictly between 0 and 1/4. If two interior coordinates i,j had a_ij≥0, transfer weight between just those coordinates. The quadratic on that segment has leading coefficient −a_ij≤0, so some endpoint achieves no greater value and has fewer interior coordinates, contradiction. Hence every interior pair has a negative edge. Three negative edges cannot form a triangle, so there are at most two interior coordinates.

There are now only two support types. With no interior coordinates there are four weights 1/4; equal prices on their four triples realize the pair marginals. Exactly one interior coordinate is impossible because the sum is a multiple of 1/4. With two interior coordinates there are exactly three saturated weights of size a=1/4 and two remaining weights b,c with b+c=a. Use the following prices on triples of given type, writing A for a large coordinate:
```
one A, b, c:       D = bc/3
two A, b:          B = (ab−D)/2
two A, c:          C = (ac−D)/2
three A:           T = a²−B−C = a²/2+D.
```
All are nonnegative, and the four pair types have prices 3D=bc, 2B+D=ab, 2C+D=ac and T+B+C=a². Thus every minimum of the dual quadratic can be tested on a decomposable configuration, proving it is nonnegative. Cone duality gives the required prices for the original packet.

**Sharpness above one quarter.** On four vertices, every triangle contains exactly one edge from each opposing-edge matching. Therefore the sums of pair prices over the three opposing matchings must agree. Four distinct weights violate that identity since, for example, the difference of two such sums is (w_1−w_4)(w_2−w_3). Four distinct reciprocal prime weights can be taken arbitrarily close to equal by the prime number theorem, so every larger universal cap fails even for prime weights. At such a failed marginal problem the constant pair cover is not optimal, by finite linear-programming duality and the fact that equality of total cost would saturate every pair.

**Transfer to higher packet size.** For pair guards on k-sets, use dual arrays with every K_k edge sum nonnegative. The same capped-simplex transfer proves that a worst test uses at most k−1 interior coordinates, since k negative-clique vertices would contradict that dual constraint. This reduces a proposed reciprocal-integer cap to finitely many numbers of saturated and interior weights, with a continuous simplex of at most k−2 free coordinates. It does not by itself solve those residual simplex tests, nor decide the triple-guard tetrahedron problem.

**Integer check of the boundary prices.** With unnormalized a=m, b=u, c=m−u, multiply every marginal and price by 6 and check all 2,144 choices 1≤m≤64, 0≤u≤m:
```js
let checks=0;
for(let a=1;a<=64;a++)for(let b=0;b<=a;b++){
 const c=a-b, D=2*b*c, B=3*a*b-b*c, C=3*a*c-b*c, T=3*a*a+D;
 if(Math.min(D,B,C,T)<0 || 3*D!==6*b*c || 2*B+D!==6*a*b ||
    2*C+D!==6*a*c || T+B+C!==6*a*a)throw Error('marginals');
 checks++;
}
console.log(checks);
```

This is an exact sharp finite guard-price theorem, not a solution of unrestricted Erdős #25.
