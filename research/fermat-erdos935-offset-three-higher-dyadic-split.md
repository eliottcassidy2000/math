# The second dyadic rung for the +3 Pell offset: split primes only

Continue the [index-parity screen](https://github.com/eliottcassidy2000/math/blob/f7ecef68ffd624d37043def90d52e0313da97244/research/fermat-erdos935-offset-three-parity-chebotarev-screen.md). Write α=3+2sqrt(2), and x_j=(α^j+α^(-j))/2. Let p>3 satisfy the bare quadratic conditions for dividing x_j²+2. In the norm-one group T over F_p (F_p^* on the split branch), write s²=−2, z²=−3. The four candidate values of α^j are b,b^(-1),−b,−b^(-1), where b=s+z, because (s+z)(s−z)=1. On the nonsplit branch z is in F_(p²) and changes sign under Frobenius, verifying norm one.

## Nonsplit: no further restriction, even for actual hits

The quadratic screen gives p≡1 or 3 mod 8; nonsplit primes are exactly 3 mod 8. Then |T|=p+1 has 2-part exactly four. Moreover α is nonsquare in T: its square roots are ±(1+sqrt(2)), both having norm −1. Thus ord(α)=4d with d odd. If an even j is an actual hit, j+2d flips α^j to −α^j and is still a hit. One of these two indices is 0 mod 4. On that index class modulo 4d, CRT gives hits at indices divisible by any specified power of 2. So no deeper rung removes a nonsplit prime that actually occurs at even index. In the necessary two-primary screen the nonsplit contribution is constant as well: a 2-primary target of order ≤2 can be made identity by selecting its sign. The degree-eight even screen and the degree-sixteen compositum from the previous note show that this unaffected nonsplit screen has density 1/16, before any odd-order membership check.

## Split: the second step really removes primes

Write p−1=2^k m with m odd, and let the 2-part of the order of α be 2^e. The exact test **on the two-primary projection** for 2^a|j is whether either b or −b has projected order dividing 2^max(e−a,0). Equivalently one of the two signs raised to m·2^max(e−a,0) gives 1. The odd-order orbit condition is not included. Inversion causes no extra case.

At p=97 choose sqrt(2)=14, s=17, z=26. Then α=31 has order 48 (its 24th power is −1 and its 16th is 61); b=43 has fourth power 36 and eighth power 35, hence projected order eight. The sign has the same projected order. The first rung works and the second cannot. More concretely direct recurrence finds actual hits exactly at j≡2,22,26,46 mod 48. Thus 97 occurs but only at indices 2 mod 4.

A direct finite split-branch replay on p<100000 finds 423 primes satisfying the bare quadratic screen. Rungs a=0,1,2,3,4,5 keep respectively 423,249,213,203,199,199 under the two-primary test. Compute e by repeated squaring of α^m, and apply the displayed exponent test to the signs; these counts are not claims about the natural densities at the split higher rungs.

Archive prompts: [Gray-code antipodal erosion](https://github.com/eliottcassidy2000/math/commit/a7a6443b0bf9f93a6265c60fbdc1148972bfea7e) for the two signs that have to be kept together, [Fibonacci Frey split clocks](https://github.com/eliottcassidy2000/math/commit/fc31296a47a20996242893a3025868349d79e29d) for separating the order projection from the actual return, and [the Fermat–Platonic quarter-turn](https://github.com/eliottcassidy2000/math/commit/d482e07920e6fc5e948768d31ca122e08e67e459) for recognizing the rigid order-four component. This narrows the +3 branch, not the high valuations that would settle #935.
