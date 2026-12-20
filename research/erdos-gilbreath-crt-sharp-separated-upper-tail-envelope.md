# Exact relaxed upper common-tail wall under a separation law

The [distinct-prime cap theorem](https://github.com/eliottcassidy2000/math/blob/6aede6463551e2662b33e321c7faa082871dedc7/research/heraclitus-gilbreath-distinct-prime-common-tail-envelope.md) sharpens the **lower** wall for H at fixed R. For tails known to have separated scales, there is also an exact relaxed **upper** wall. The optimum is the sequence taking equality at **every consecutive separation bound**, with the initial weight determined by R. This sharpens the [thin-strip estimate](https://github.com/eliottcassidy2000/math/blob/b1b0108f8522a603639862ad6ea054c79cbcc42e/research/erdos-gilbreath-crt-thin-strip-optimizer-continuation.md) as a variational statement; prime attainability is not asserted.

## General separation profile

Suppose the ordered weights satisfy 0<=x_1<=h<1/4 and x_(i+1)<=φ(x_i), with φ continuous nondecreasing, φ(0)=0, and φ(x)<=ρ x for some ρ<1 on [0,h]. This includes φ(x)=x/4 and the combined optimizer bound φ(x)=min(x/4,8192 x^(4/3)) above the effective cutoff. Define
```text
y(x) = log((1−x)/(1−2x)),
J(y) = log(3e^(−y)−2),
Y = −log R = sum_i y(x_i),    log H = sum_i J(y(x_i)).
```
For a fixed feasible Y, there is a unique a in [0,h] such that z_1=a, z_(i+1)=φ(z_i), and sum y(z_i)=Y. The sum varies strictly increasingly because its first term does, and continuously by uniform geometric domination. Its value at h bounds every feasible sum by termwise comparison.

Now compare x with z. If x_i<=z_i at any index, every later x_j<=z_j, by monotonicity of φ and equality in the z recursion. Thus the y-weight differences can only switch from positive to nonpositive, never back. Since their total is zero, every sorted cumulative y-mass of x is at least the corresponding one for z. The equality orbit z is therefore the least concentrated feasible profile.

The function J has strictly negative second derivative,
```text
J''(y) = −6 e^(−y)/(3 e^(−y)−2)^2 .
```
By concave majorization (valid for these summable profiles by taking finite prefixes and subdividing the remaining masses into equal slots), log H(x)<=log H(z). For strictness, if x≠z there is a finite transfer from a larger to a smaller coordinate that preserves the majorization while strictly increasing the J sum, just as in [the strict infinite majorization argument](https://github.com/eliottcassidy2000/math/blob/2ead48b56e943fc03b76cb6e5eb2a44b57996d4c/research/erdos-gilbreath-crt-optimal-roster-majorization-antichain.md). Hence the exact upper wall for the relaxed model is H(z), uniquely. The ordinary diffuse cubic is not achievable under nontrivial separation.

For the fixed ratio φ(x)=ρx, the upper wall near R=1 reads
```text
log H_max = −3Y − 3 [(1−ρ)/(1+ρ)] Y² + O_ρ(Y³).
```
Indeed y(z_i)=aρ^(i−1)+O(a²ρ^(2i−2)), Y=a/(1−ρ)+O(a²), and sum y(z_i)^2=a²/(1−ρ²)+O(a³). At ρ=1/4 the quadratic coefficient in log H is −9/5, rather than zero for the diffuse cubic. For the cube-strength law the effective ratio tends to zero and the limiting coefficient is −3, agreeing with the first curvature of the one-slot line.

This is a constraint on optimizer or other separated tails in the fixed-carrier CRT model. It is not assumed for arbitrary prime tails, and it does not decide exact branch ties or prime adjacency.
