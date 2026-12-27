# Symmetric hit allocation: exact 3/2 ballot power for finite-state parity controllers

Status: necessary occupancy theorem for finite or infinite injective positive shortcut Collatz histories. The unconstrained conjecture remains open.

The [polylogarithmic two-ended checkpoint proof](https://github.com/eliottcassidy2000/math/commit/e303faf91e8170b088ac8f66f585106c0f4a830d) constructed a moving-barrier survival estimate and finite-state Markov counting law. A symmetric physical hit-height budget removes its remaining slow factor. Here we formulate and verify a general finite-state criterion, including arbitrary fixed forbidden odd-run length, and compute the exact asymptotic entropy deficit of that restriction.

## 1. General controller criterion

Let a finite primitive directed graph with 0/1 edge labels specify allowed words by its paths (multiple presentations only increase the word count). Assume two equal-length paths between the same named states have different numbers of 1 labels. Define M(w) by summing positive edge weights w^label over transitions, and lambda(w) its Perron root. Suppose some w>1 satisfies
    d log lambda(w)/d log w=alpha=log_3 2.
Put H=log_2 lambda(w)−alpha log_2 w, and assume H>0. Then every actual finite or infinite pairwise-distinct positive shortcut Collatz orbit segment obeying the controller satisfies uniformly
    V(X)=#{visited states ≤X}=O_graph(X^H/(log X)^(3/2)).
If the controller applies only to a tail, count that tail. This is just an upper bound if words have multiple graph presentations. No actual parity is randomized.

Proof details for the controller: its Perron right vector transforms M into a finite Markov chain with transitions p_e=w^label v_end/(lambda v_start); stationary mean of the label is alpha by differentiating the simple eigenvalue. A path's inverse probability is bounded by const·2^(kH) w^(−S_k), where S_t=A_t−alpha t. The stationary law is a valid counting measure, with a constant factor for a particular initial state. Poisson equation for the expected centered increment gives a bounded correction making S_t a martingale; the reversed chain has the same stationary mean and its own correction.

Primitivity lets us attach equal-length fixed prefix/suffix bridges to the two differing-count paths, so for every pair of initial/final states there are two paths of a COMMON fixed length L with common positive count difference d. All their conditional probabilities have a uniform positive lower bound. This yields positive uniform L-block martingale variance, in both directions (the correction depends only on the common endpoints). It also gives uniform middle local concentration O(k^(−1/2)): condition a length-k path on its L-block boundary states. The independent conditional block counts each contain a mixture of fixed positive mass on a fair two-point variable with separation d. Conditional on the mixture indicators and other values, their selected fair coins give maximum atom O(1/sqrt(number selected)); a binomial tail bounds the probability of too few selected. A bounded remainder does not affect the estimate. In particular no aperiodicity of the additive lattice beyond the common nonzero d is required.

## 2. Symmetric at both ends in physical time

Let k=ceil(log_2 X). Uniform reciprocal summability from the [critical entropy recursion](https://github.com/eliottcassidy2000/math/commit/d6d519a7a6507ba966004ebc306d4a5f8be7e265) applies also to finite injective histories: discard the last at most k positions if their forward images are unavailable, adding +k to the recursion. Consequently the physical carry factor over any subsegment is at most an absolute C_0.

Choose c>1/H and sufficiently large fixed B. At every t=1,…,k test the height
    Y_t=X/[B(1+min(t,k−t))^c].
If a visited start x≤X has S_t≤−g_t where
    g_t=log_w-independent log_3(C_0 B)+c log_3(1+min(t,k−t)),
its t-th image is ≤Y_t. (The first term simply means log_3(C_0 B).) These shifts are separately injective on the named segment and their images are still visited; charge successful starts by Σ_t V(Y_t). Finite segments may additionally be charged +k for the last k states. The induction function f(X)=X^H/(log X)^(3/2) has
    Σ_t f(Y_t)/f(X) ≤ (1+o(1)) B^(−H) · 2Σ_{r≥0}(1+r)^(−cH),
because log Y_t=log X−O(log log X). Choosing B large makes this <1/2. Importantly at t=k the shrink cutoff is X/B, not X/polylog or X/k^c. It is the endpoint, not the maximum intervening barrier, that enters the counting tilt.

Every unsuccessful word obeys S_t>−g_t. In the first third the lower barrier is a logarithmic wall g_t=O(1+log(t+1)). In the last third reverse increments R_u=S_k−S_(k−u). For endpoint S_k∈[−g_k+j,−g_k+j+1), the reversed walk stays below j+1+c log_3(1+u). The reversed initial offset is controlled by j, not by log k.

For either outer part, a bounded mean-zero martingale (after the finite-state correction and fixed-length block skeleton) has survival to n under a one-sided growing barrier L+C log(t+1) of order O((L+1)/sqrt n). To verify: stop on lower crossing, upper sqrt n, or n, as in the earlier mesh proof. Endpoint expectation and quadratic variation bound the survival probability by C(1+E g(stopped time))/sqrt n, enlarging constants for small n or L>sqrt n. The expected barrier is bounded by L+C+CΣ_{t≤n}u_(t−1)/(t+1) with u_t the survival tail. Thus v_n=sqrt(n+1)u_n obeys v_n≤C(L+1)+CΣ v_(t−1)/(t+1)^(3/2); discrete Gronwall with a finite sum yields the claim. The sign-reversed version is identical. Constants do not depend on n or L. If L+C log(n+1)>sqrt n but L≤sqrt n, that upper bound is at most a constant times sqrt n for all n, as needed in the quadratic stopped estimate.

The two survival factors are O(1/sqrt k) and O((j+2)/sqrt k). The middle local count has O(1/sqrt k) maximum atom. For the stationary finite Markov law sum over the literal outer paths and bound the intervening prescribed-count bridge, discarding its terminal-state constraint to upper bound its probability; the last segment's conditional entry probability differs from stationary segment mass by at most the reciprocal of a fixed stationary weight. This yields the product bound O((j+2)k^(−3/2)) for an endpoint interval. The word-count weight is at most const·2^(kH)w^(g_k−j). Since g_k=log_3(C_0 B) is constant and w>1, summing j gives O(2^(kH)k^(−3/2)). Parity addresses are injective within [1,X] because 2^k≥X. Hence
    V(X) ≤ Σ_t V(Y_t)+O(X^H/(log X)^(3/2))+k.
The preceding contraction closes the induction uniformly over all histories. The +k term is absorbed for H>0. This proves the exact log power without the mesh, by preserving both named relative times.

## 3. Forbid m+1 consecutive odd steps

For any fixed m≥2, use the trailing-ones automaton with states 0,…,m. A zero resets the run, a one increments it unless forbidden. The primitive graph admits equal-length differing-count paths via reset and an optional isolated one. Write Z_m(z)=Σ_{j=0}^m z^j. The Perron substitution is lambda=Z_m(z), w=z Z_m(z). The induced independent interzero run law is proportional to z^j for j=0,…,m. Choose z=z_m to have z Z'_m(z)/Z_m(z)=alpha/(1−alpha), possible and unique since that mean strictly increases from 0 to m. At w=1, zZ_m(z)=1 forces z≤? in fact z∈(1/2,1) and the corresponding run mean is <1: at the root Z_m(z)=1/z, the mean equals z²Z'_m(z); differentiating the finite geometric sum or using truncated run law gives mean<1. More simply the unweighted word entropy is maximized at density ≤1/2: complement only restricts long ones, and the count by a ones is [t^a]Z_m(t)^(k−a+1), whose dominant density is below 1/2; the direct check at z=1/2 gives w<1 and at the w=1 root the finite geometric normalization implies mean<1. For an explicit calculation at w=1, relation 1=z+…+z^(m+1) gives 2z−1=z^(m+2); using zZ'_m/Z_m=z/(1−z)−(m+1)z^(m+1)/(1−z^(m+1)) and z^(m+1)=(2z−1)/z shows mean=(z−(m+1)(2z−1))/(1−z)<1 because difference of numerator and denominator is −m(2z−1). Hence required mean alpha/(1−alpha)>1 implies w>1.

The all-visit exponent is
    H_m=(1−alpha)log_2 Z_m(z_m)−alpha log_2 z_m.
H_2=.3591939955846…, H_3=.7287541014096…, H_4=.8456700708963…, increasing to H_infty=H_2(alpha) (the binary entropy of alpha; notation H_m here is the run-bound family). For m=1 or m=0 every such finite-state run tape has upper mean <alpha and cannot persist on an infinite injective positive orbit, by the bounded carry. The above theorem yields finite-history storage bounds at each fixed m≥2, with constants depending on m, not uniform as m grows.

The exact deficit for growing forbidden-run cap is
    H_infty−H_m = (1−alpha) alpha^(m+1)/ln 2 + O(m² alpha^(2m+2)).
Proof: in natural log units minimize f_m(z)=(1−alpha)ln Z_m(z)−alpha ln z. The untruncated f_infty has nondegenerate minimum at z=alpha. Since Z_m(z)=(1−z^(m+1))/(1−z), f_m differs by (1−alpha)ln(1−z^(m+1)). Its derivative perturbation at alpha is O(m alpha^m), and its second derivative on a shrinking neighborhood is bounded away from zero. The new minimizer has z_m−alpha=O(m alpha^m) by the mean-value theorem (first use strict monotonicity and compare derivative at alpha and alpha+Cm alpha^m). The improvement in minimum relative to evaluation at alpha is O(m² alpha^(2m)), equivalently O(m² alpha^(2m+2)) with a fixed absolute alpha-dependent constant. Expanding the log at alpha gives the displayed deficit. This is a literal exponential loss of allowed high-density symbolic carriers, not a density assertion about prime gaps or actual Collatz trajectories.

Partial summation at the *critical* power H gives Σ_{visited x>X} x^(−H)=O((log X)^(-1/2)), uniformly; the finite-history correction does not change it. Thus an encoding of a 2^s-state distinct counter history with bounded b-bit physical configuration markers requires b≥s/H+(3/(2H))log_2 s−O(1), even with unbounded intermediate states, provided it is a single distinct history. This does not contradict Turing completeness with a more expensive encoding.

## Numerical control

The following illustrates the exact saddle equation and asymptotic deficit through m=24; the proof is analytic, not an extrapolation.

```js
const replay=()=>{let rows=[];let a=Math.log(2)/Math.log(3),H=-a*Math.log2(a)-(1-a)*Math.log2(1-a);for(let m=2;m<=24;m++){function Z(z){let s=0,t=0;for(let i=0;i<=m;i++){let v=z**i;s+=v;t+=i*v}return [s,t/s]}let lo=0,hi=4;for(let j=0;j<70;j++){let mid=(lo+hi)/2;if(Z(mid)[1]<a/(1-a))lo=mid;else hi=mid}let z=(lo+hi)/2,h=(1-a)*Math.log2(Z(z)[0])-a*Math.log2(z),asym=(1-a)*a**(m+1)/Math.log(2);rows.push([m,z,h,(H-h)/asym])}return rows};
console.log(replay());
```
