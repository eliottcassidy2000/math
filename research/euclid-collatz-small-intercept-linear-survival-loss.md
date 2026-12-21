# The continuous Collatz survival rate loses order b at small intercept

[Erdős's renewal construction](https://github.com/eliottcassidy2000/math/blob/8f0d4f9dba3cdae4c81cc8ee8ab39dd0fe15d8f7/research/erdos-collatz-continuous-obstruction-eighty-one-hundredths.md) gives 1−R(b)≤b+O(b² log(1/b)) for the exact continuous comparison rate R(b). In the other direction there is an absolute c>0 such that 1−R(b)≥c b for sufficiently small positive b. Thus **1−R(b)=Θ(b)** as b→0. The proof uses a return-time clock, not waiting a full log(1/b) at every failed attempt. The leading constant (or a possible oscillation in it) is not determined.

Use [Hardy's scalar-rate reduction](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md): the continuous envelope has the rate of the scalar affine chain with even x/2, odd (3x+1)/2, fair bits, and killing at x≤b after the initial time. Work with the unabated affine chain for the upper bound below.

## Uniform return clock

At q=1/2, concavity gives E[X′^q|X=x]≤ρ(q)x^q+C with ρ(q)<1 and C fixed. Choose fixed K≥1 and θ<1 such that the right side is at most θx^q for x>K. Let τ_K be the first arrival at x≤K. For starts x≤K′=(3K+1)/2, the tail bound
```text
Pr_x(τ_K>n) ≤ (K′/K)^q θ^n
```
follows by iterating the killed q-moment and dividing by K^q. Hence τ_K has a uniform exponential moment at some positive rate.

## Restart on the first failure, not after the full word

Start a trial whenever X≤K. Put L=ceil(log₂(K/b)) and p=2^(-L), so b/(2K)<p≤b/K. Read until the first odd bit or until L consecutive even bits have been read. The latter certifies a hit of x≤b. Otherwise the odd update leaves X≤K′; wait for the next return to X≤K and start a new trial.

Call D the total length of one trial including its return if needed. The time until the first odd is geometric, and the conditional return time from any possible odd endpoint has a uniform exponential moment. Thus E[exp(a₀D)]≤M for some absolute a₀,M>0, uniformly in b and the starting value in [0,K]. For 0≤a≤a₀, convexity of exp(aD) as a function of a gives
```text
E[exp(aD); failure] ≤ 1−p + (a/a₀)(M−1).
```
Choose a=a₀p/(2M). The right side is at most 1−p/2. The success term satisfies E[exp(aD); success]≤M. Markov restart therefore bounds the exponential moment of the time until the first successful trial by M Σ_{j≥0}(1−p/2)^j=2M/p. If an incidental visit to x≤b already occurred before a successful trial, it only makes the true killing time earlier.

It follows that survival through t is at most (2M/p)exp(−at), and R(b)≤exp(−a)≤1−cb for small b. This matches the known order of the one-sided renewal bound. It is a statement about the real-height fair-parity envelope and neither asserts anything about a specific positive integer orbit nor uses the integer-cylinder zero-intercept result.
