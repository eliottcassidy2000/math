# Fixed tail heights have a finite-jump asymptotic

This complements the [large saddle threshold](./erdos50-prime-core-tail-second-order-saddle.md) and [heavy prime cylinders](./erdos50-heavy-prime-cylinders-liouville-and-maximal-local-spikes.md) for the independent-prime model of Erdős 50. Let w_p=log(p/(p−1)), T_Y=Σ_(p>Y) B_p w_p with independent P(B_p=1)=1/p, and normalize by the exact cutoff jump w_Y=log(Y/(Y−1)) for real Y>1. Put A=log Y. For fixed s>0 let m=floor(s)+1. Then
```
 P(T_Y/w_Y > s) ∼ I_m(s) A^(−m),
 I_m(s) = (1/m!) ∫_[0,1]^m 1_{u₁+…+u_m>s} ∏(du_i/u_i).
```
In particular I_2(1)=ζ(2)/2=π²/12. This yields an explicit next-order term for the actual totient law at the left endpoint, not the open derivative claim at arbitrary addresses.

## Finite-jump proof including the integer thresholds

Write u_p=w_p/w_Y<1 and truncate to u_p≥ε=A^(−K), for fixed K>m+4. The expected discarded jump sum is O(ε/A), by partial summation of Σ p^(-2) beyond a constant multiple of Y/ε. With δ=A^(−2), Markov makes the probability of a discarded sum larger than δ be o(A^(-m)). The retained independent Bernoulli trials have total intensity O(log A/A). Thus the probability of at least m+1 successes is O((log A/A)^(m+1))=o(A^(-m)). For m retained successes, the factor for no other successes is 1+O(log A/A), uniformly in the chosen primes. Removing tuples with a repeated prime costs O(Y^(-1) poly(log A)), using Σ_(p>Y) p^(-2)=O(Y^(-1)).

The quantitative prime number theorem, exactly as for the [saddle's independent-prime intensity](./erdos50-prime-core-tail-second-order-saddle.md), gives on this retained range
```
 Σ_(p: u_p in J) 1/p  =  A^(-1)(1+O(log A/A)) ∫_J du/u
                          + O(exp(−c√A) poly(A))
```
uniformly for subintervals J⊂[ε,1]. To see the uniform form, use u_p=(Y/p)(1+O(1/Y)) on the range, partial summation between the two indicated endpoints, and log p=A+O(log A). The prime-counting error at either endpoint gives the exponential term uniformly, including empty or very short J. Apply this interval bound successively in the m coordinates of the threshold region (its outer kernels are monotone in each coordinate; equivalently, use the interval bound with bounded-variation increments). One obtains the product du/u integral at precision o(A^(-m)), since m is fixed and each retained intensity after multiplication by A is only O(log A). The limiting integrals at thresholds s and s−δ agree: for nonintegral s all contributing coordinates are bounded away from zero, since s>m−1. At s=m−1, if one coordinate u is small the other m−1 deficits from 1 must total less than u (or u+δ at the lower threshold). The near-zero integral is thus bounded by an integral of (u+δ)^(m−1)/u over u≥ε, whose small cutoff contribution δ^(m−1)log(1/ε) tends to zero. This also proves finiteness of I_m(s).

There is one fewer-jump issue exactly at an integer threshold. If s=m−1, then m−1 retained successes can come within δ of s only if *each* lies in (1−δ,1). The probability is O((δ/A)^(m−1)) plus exponentially small errors, hence o(A^(-m)). With fewer than m−1 successes there is a fixed gap. At nonintegral s≤m the m−1 jump maximum is already bounded away from s. These bounds sandwich the event with and without small jumps, and the 1/m! division changes ordered prime choices into subsets. For s=1 the integral is (1/2)∫₀¹[−log(1−u)]du/u.

## An exact relative correction at zero

For the full sum X=Σ B_p w_p, choose real Y by w_Y=r. A selected prime p<Y forces X>r. Equality at p=Y cannot contribute positive probability because the remaining tail is almost surely positive (the Bernoulli prime sum diverges). Therefore, writing ν for the law of X,
```
 ν([0,r]) = [Π_(p≤Y)(1−1/p)] · [1 − π²/(12 (log Y)²) + o((log Y)^(-2))].
```
In particular the leading equivalent is e^(−γ)/log(1/r) by Mertens. The correction is the contribution from the **first pair** of allowed primes that together overshoot the cutoff, not a derivative of the large-height saddle. This concerns one endpoint and fixed-height tail windows; it does not control overlapping prime cylinders at an arbitrary moving center in Erdős 50.
