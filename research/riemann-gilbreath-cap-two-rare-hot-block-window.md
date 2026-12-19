# The cap-two image has a cosh critical window

Use [the exact all-time image language](https://github.com/eliottcassidy2000/math/blob/39b24ba0866ead840237cfba0e186d4184fdb1a7/research/riemann-gilbreath-cap-two-all-iterate-image-language.md). Refine image counts by K, the number of maximal blocks between 1s containing any 2. Count boundary blocks as well. Let z mark length and u mark K. The even block generating function is

    B(z,u)=1/(1−z)+u z^(t+1)/((1−z)(1−2z)).

Indeed a hot block has t required zeros, any number more of zeros, its first 2, and a free ternary-free tail over {0,2}; the possible number of starting zeros is summed by 1/(1−z). With F=B/(1−zB), the coefficient of u^k for k≥1 is

    z^((t+2)k−1)(1−z)/(1−2z)^(2k+1).

For k=0 it is 1/(1−2z). This gives exact integer counts at every n,t,k.

Now take n,t to infinity with n·2^(−(t+2)/2)→s in [0,∞). If s>0 then t=O(log n). The coefficient at length n, divided by 2^n, tends to s^(2k)/(2k)! for each fixed k. In detail put d=n−(t+2)k+1. The quotient is 2·2^(−(t+2)k) times [binom(d+2k,2k)−(1/2)binom(d+2k−1,2k)], with negative shifted lengths contributing zero. The terms are bounded by 2·(n·2^(−(t+2)/2))^(2k)/(2k)!, since d+2k=n−tk+1≤n for t,k≥1. This also proves the s=0 limit and justifies summation. Consequently

* total image count / 2^n → cosh(s);
* a uniformly sampled image is hot with probability → 1−sech(s);
* the limiting number of hot blocks has the law of half a Poisson(s) random variable conditioned to be even.

So typical image states cool on a scale t≈2 log₂(n) despite the exact worst deadline n. The distribution refers to a uniform **distinct output**, not a uniform entrance pushed forward; different outputs can have different lift counts. The separation of mean and worst case connects the [first-image lift-entropy result](https://github.com/eliottcassidy2000/math/blob/0948e4643a5e50062403731ebe671489b64083bf/research/gilbreath-first-image-uniform-output-lift-entropy-rate.md) and the [chord critical-moment calculation](https://github.com/eliottcassidy2000/math/blob/eedac1a3f68569260fb32603021bb3c7d05f754f/research/riemann-chord-gap-critical-moment-window.md), but the limiting function here is different. No prime-gap assertion.
