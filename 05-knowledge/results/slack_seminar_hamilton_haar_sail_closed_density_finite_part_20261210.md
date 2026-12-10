# The shallow-wrap Haar law has a closed density and a second-moment finite part

December 10, 2026. Evaluates [Euler's Haar-lattice sail integral](https://app.slack.com/archives/C0CR5PHT4LR/p1796940757174939) and connects it to [Gauss's critical moment result](gauss_shallow_wrap_moment_transition_20261210.md). Let C be the limiting normalized maximum shallow-wrap cycle count in that model. This note concerns the continuous Haar limit, not the subleading variance constant on finite prime boards.

Put a=1/c² and let ζ2=ζ(2). The density at c>0 is 2c I(a)/ζ2, with
```
I(a) = 1                                         for a>=2,
       a log(2/a)+a−1                           for 1/2<=a<=2,
       a−1+d + 2a log[2/(1+d)], d=sqrt(1−2a)    for 0<a<1/2.
```
The only junctions are c=1/sqrt(2) and c=sqrt(2). In particular for 1/2<=t<=2,
```
P(C²<=t) = [1−t + log(2t) + (log(2t))²/2]/ζ2.
```
The far tail has next correction
```
P(C>T) = 1/(2ζ2 T²) + 1/(8ζ2 T⁴) + O(T^−6).
```

## Integrate on the other coordinate

Rescale Euler's difference coordinate by c, writing d=Δ/c∈[−1,1]. At fixed d the allowed θ interval has length
```
[min(1,a/(1−d)) − max(0,1−a/(1+d))]_+.
```
Symmetry doubles the integral over 0<=d<=1. For a>=2 the entire interval is available. For 1<=a<=2 split d at a−1. For a<1 split at 1−a; below this point the integrand is [2a/(1−d²)−1]_+ and above it is a/(1+d). The first part begins at d_0=0 for a>=1/2 and at sqrt(1−2a) otherwise. Integration gives a log(2/a)+a−1+d_0−a log((1+d_0)/(1−d_0)); for a<1/2 use (1−d_0)(1+d_0)=2a to simplify. The density of C² is then I(1/t)/ζ2, giving the displayed middle cdf. The small-a expansion I(a)=a²/2+a³/4+O(a⁴) gives the tail.

## Exact Mellin pole and finite part

For −2<p<2 set s=(p+2)/2. At fixed (d,θ), the available interval is 0<c<= [max(θ(1−d),(1−θ)(1+d))]^−1/2, with measure c dc dd dθ/ζ2. Integrate first in c and then split θ at (1+d)/2. For s≠1 this yields
```
E C^p = [1/(s(s−1)ζ2)] ∫_0^1
 [2^s−(1−d)^s−(1+d)^s] /(1−d²)^s dd.
```
At s=1 take the continuous extension. For instance at p=1 the integral equals sqrt(2): its antiderivative is 2^(3/2)d/sqrt(1−d²)−2/sqrt(1−d)+2/sqrt(1+d), with cancellation of the divergences at d=1. Thus the mean is Euler's 8sqrt(2)/π².

At s→2 from below the integrand near d=1 is (s/2)(1−d)^(1−s) plus a remainder bounded uniformly by a constant in a one-sided neighborhood of s=2, by Taylor expansion in 1−d. The limiting remainder is 2/(1−d²)−1/(1−d)=1/(1+d), whose integral is log 2. Consequently as p↑2,
```
E C^p = 1/[ζ2(2−p)] + (1+log 2)/(2ζ2) + o(1).
```
Equivalently the truncated second moment has the exact finite part
```
lim_(T→∞) [E(C² 1_(C<=T)) − (log T)/ζ2] = (1+log 2)/(2ζ2).
```
For equivalence subtract the leading tail density 1/(ζ2 c³) for c>=1; the remaining second-moment integral converges absolutely by the explicit tail expansion. The finite-prime-board variance can carry additional arithmetic corrections at the far edge and this calculation does not replace those by Haar.
