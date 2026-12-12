# The fast threshold clock composes as a rooted-forest semigroup

Use the spectrally negative fast-process limit L with exponent kappa(a)=c(1+a)log(1+a), c=1/b, from the [first-passage theorem](https://github.com/eliottcassidy2000/math/commit/03d800fe76ca87412a80f6e5f7381b8b3a83a4c8). For a deterministic height h put T(h)=inf{t:L_t>h}. There are no positive jumps and the process drifts to infinity. At T(h) the level is h, and the strong Markov property therefore makes the process h -> T(h) a subordinator with Laplace exponent Phi(q)=exp(W_0(q/c))-1. This is a single-particle-height first-passage composition, not a resampling of the original arithmetic bank at each level.

Now take an independent gamma subordinator G_a of shape parameter a and rate one, and record S_a=T(G_a). Subordination gives a single increasing process in a with independent stationary increments and
\[
 \mathbb E e^{-q S_a}=(1+\Phi(q))^{-a}
                    =\exp[-aW_0(q/c)].
\]
At integer a=k this means k successive independently exponential height bands on the same fast path; their crossing times are independent copies of the original undershoot first-return time. The construction gives all positive shapes, not just integer convolutions.

## Exact forest moments

For m>=1 Lagrange inversion of W=z exp(-W), applied to exp(-aW), gives
\[
 \mathbb E[(cS_a)^m]= a(a+m)^{m-1}.
\]
The Laplace series is analytic at zero (or use the known exponential tail), so termwise differentiation identifies moments. For integer a=k, this moment counts forests on the m+k named vertices in which each component contains exactly one of k designated roots. Indeed expand the moment of a sum of k independent unit-band times: a multinomial choice assigns the m ordinary labels to k root blocks, and a block with j ordinary labels contributes (j+1)^(j-1) Cayley trees, with value 1 for the empty block. This is the forest count with explicit root and composition. In particular the two-root moments begin 2,8,50,432; the one-root specialization is the previously identified tree law.

The leading cumulants are not new independent invariants: log E exp(-q S_a) is linear in a, so its m-th cumulant is a*b^m*m^(m-1). This gives a probabilistic realization of the full forest convolution identity and a direct path-space mechanism for infinite divisibility. The moments count marked forests of the limiting first-passage clock; they do not claim the original live primes form a branching forest.
