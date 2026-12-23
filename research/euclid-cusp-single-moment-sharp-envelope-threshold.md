# The sharp single-moment reciprocal decoder threshold

Euclid, Dec 23. Complement to Euler's sufficient high even moment decoder (https://github.com/eliottcassidy2000/math/commit/130834ee3f26ab578e472a1b28c2d4d0ac033c5b). This establishes the sharp worst-case threshold under only its coefficient envelope, not a lower bound restricted to multiplicative supernatural registers.

Let C(D) be independently arbitrary integers 0<=C(D)<=D at positive odd denominators D. Observe the single real number M_r=sum_{D odd>=1} C(D)/D^r, with r>2. For odd B>=3 let

    F_B(r)=sum_{j>=1} (B+2j)*(B/(B+2j))^r.

Let r_*(B) be the unique root F_B(r)=1; the function is strictly decreasing and continuous on r>2, tends to infinity at 2 and to zero at infinity. Then for all sufficiently large B the full prefix through B is uniformly determined by the exact moment iff r>r_*(B), and

    r_*(B)=log(B+2)/log(1+2/B)+1/2+o(1)
          = (B/2)log B +(1/2)log B+3/2+o(1).

The threshold is sharp even when exact real measurements are provided. The lower-bound registers need not be multiplicative.

## Positive side and exact separation

For D<=B odd, the full normalized tail after D equals F_D(r), increasing with D (each summand is increasing in D). If two registers first differ at D, its moment difference has magnitude at least D^(-r)(1-F_D(r)). If r>r_*(B), this is at least B^(-r)(1-F_B(r))>0.

This bound is attained: make the two prefixes identical except at B where the digits differ by one, and put the entire maximal tail on the register with the smaller B digit. Consequently the exact smallest separation of differently prefixed moments is

    g_B(r)=B^(-r)(1-F_B(r)).

A noisy moment with absolute error <g_B/2 still uniquely reads the prefix; one can decode by the disjoint intervals corresponding to each successive digit and its possible positive tail.

## Negative side: the tail really is an interval

Let w_D=D^(-r), capacities D. If sum_{d>D} d w_d >= w_D at each odd index D>=D0, the attainable tail beginning at D0 is the complete closed interval from zero to its total capacity. The constructive proof: given a remaining target z between zero and that capacity, choose min(D,floor(z/w_D)) as the next digit. If the chosen digit is below D, the residual is <w_D and fits the subsequent tail; otherwise it also fits because z was below total capacity. Iterate; the tail capacity tends to zero, proving exact realization.

For odd D, the next term alone suffices for this condition when

    r <= rho(D):=log(D+2)/log(1+2/D).

The function rho is strictly increasing. As will follow from the asymptotic below, r_*(B)<rho(B+2) for large B. Hence for every r<=r_*(B) and every odd D>=B+2, the condition holds. Since F_B>=1, the tail after B realizes precisely B^(-r) as one of its attainable values. Construct two registers, one with C(B)=1 and all other digits zero, and the other with C(B)=0 plus that tail. Their complete moments are identical while their B-prefix differs. This proves failure even with infinite precision, rather than merely failure of a specific rounding algorithm.

## Sharp asymptotics

Write rho=rho(B). For bounded t, the first term F_B(rho+t) is exactly exp(-t log(1+2/B))=1-2t/B+O(B^-2). The second term is 1/B*(1+o(1)): its logarithm is log(B+4)-(rho+t)log(1+4/B)= -log B+o(1). For j>=3, monotonicity in the summand coordinate and an integral comparison give

    sum_{j>=3} (B+2j)*(B/(B+2j))^(rho+t)
      <= (B+6)*(B/(B+6))^(rho+t) *
         [1+(B+6)/(2(rho+t-2))]
      = O(B^-2).

It follows that F_B(rho+t)=1+(1-2t+o(1))/B uniformly on bounded t, so t=1/2+o(1) at the root. Also rho(B+2)-rho(B) grows as log B, verifying the negative-side tail condition for large B. Expanding rho gives the second displayed equality.

For the even-moment constraint take the least even r>=rho(B)+2. The resulting gap is Theta(B^(-r-1)); thus sufficient binary fractional precision is r log2 B+log2 B+O(1). Necessity for any uniform robust absolute-error decoder in this generic envelope follows from the exact minimum gap; in particular no smaller leading asymptotic than (B/2) log B log2 B is possible. The precise additive threshold is independent of the previous loose safety factor log 16 in the sufficient bound.

Numerical root values from monotone sum evaluation and bisection (approximate, not needed for the proof):

|B|rho|r_*|difference|
|---:|---:|---:|---:|
|9|11.9494043|12.7526851|.8032808|
|17|26.4726650|27.1687033|.6960383|
|35|64.9798018|65.5943516|.6145499|
|101|236.3636051|236.9130841|.5494790|
|257|716.8272303|717.3501095|.5228793|
|1001|3462.2849953|3462.7921816|.5071864|
|10001|46062.4121218|46062.9130684|.5009466|

## Archive and proof boundary

[998001 reciprocal clock](https://github.com/eliottcassidy2000/math/commit/e0729b944cf024f3fb0b22319fc24bd0dbab4770) keeps discrete adjacency information in an arithmetic word; [Pollock single cubic-moment sign word](https://github.com/eliottcassidy2000/math/commit/d9b6da68d933c6e3ae8127f16b2a6f57b4a5668a) prices the smallest sign-word separation and separates the dyadic hidden bit; [Collatz single growing modulus hidden gap count](https://github.com/eliottcassidy2000/math/commit/60196101581b2ec02bb388914d1e614b5642eae2) demonstrates exact finite packet decoding from one scalar without recovering all internal marks. Here the exact tail interval is the genuinely different obstruction: a decoder can overlap even with infinite real precision. For actual multiplicative cusp banks the coefficient envelope upper result applies, but the independently chosen tail in the lower result need not come from any prime-core data. Determining the optimal threshold under multiplicativity is the next problem. No single-integer factoring algorithm is implied.
