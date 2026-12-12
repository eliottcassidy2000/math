# Uniform peeling law for small precision: a Poisson frontier, with relative error

The [Mersenne padding precision law](hadamard_mersenne_padding_precision_erasure_law_20261212.md) fixes the double-log precision exponent and the number of peeled clocks. The same geometry gives a uniform result when the precision, bank and number peeled all vary, even when the retained TV fraction tends to zero.

Take the same fixed original denominator laws with TV distance T>0, bounded original denominators, and independent fresh Mersenne clocks p<=Y, active with probability 1/p. Peel the j largest active clocks and quantize at b binary fractional bits. Define
    lambda = sum_(b<p<=Y, p fresh) 1/p.
As b tends to infinity, uniformly in Y and integer j>=0,
    TV_after / T = (1+O(1/log b)) Pr(Poisson(lambda)<=j).
In particular this is a **relative** error, not merely an additive error on a probability bounded away from zero. Constants can depend on the original denominator bound.

## The largest-clock cutoff, uniform even in the extreme tails

Let N count active clocks p>b, and N' count active clocks p>b/4. No sample with N>j can retain a nonzero bin: after peeling at least one clock p>b remains, and log2(2^p-1)>b for integer p>b. The tagged upper bound from the precision law gives TV_after/T <= Pr(N<=j).

For the lower bound, require N'<=j and the log2-product of active clocks p<=b/4 to be at most b/2 minus the fixed original log denominator bound. This event leaves every relevant reciprocal in its own bin (the finite erasure argument in the linked proof). The small-clock sum has expectation at most pi(b/4)=O(b/log b), since each log-cost is at most p and its activation probability is 1/p. Markov loses just O(1/log b). The small clock sum is independent of N'. Finally N'=N+M with M the independent count in (b/4,b]. Its chance of being positive is O(1/log b), since pi(b)=O(b/log b). Hence
    Pr(N'<=j) >= Pr(N<=j) Pr(M=0).
This bounds the actual survived fraction between Pr(N<=j) and (1-O(1/log b)) Pr(N<=j), with no assumption on its size.

## Relative Poisson approximation over every tail

Let p_i be the Bernoulli rates in N, and S2=sum p_i²=O(1/b). The probability at k equals prod_i(1-p_i) times the kth elementary symmetric function of w_i=p_i/(1-p_i). Its common prefactor is e^(-lambda)(1+O(S2)). Also W=sum w_i=lambda+O(S2), and for k<=2lambda,
    k! e_k(w)/W^k
is the probability that k draws with replacement from weights w_i/W have no collision. The union bound gives a relative loss O(k² S2/W²)=O(S2). The replacement of W^k by lambda^k costs only another relative O(S2) in this range. Thus summing gives the relative approximation for j<=2lambda. For j>2lambda, both lower-tail probabilities are at least one half by Markov, and ordinary additive Poisson coupling gives total variation O(S2): couple each Bernoulli rate p_i with a Poisson of that mean at cost at most p_i². The relative conclusion follows there too, with lambda=0 immediate. This proves the uniform law.

## Interpretation of the moving budget

If lambda->infinity and j=floor(lambda+x sqrt(lambda)), the retained fraction tends to Phi(x). For any desired fraction f strictly between zero and one, the least required number of peeled clocks is
    lambda + Phi^(-1)(f) sqrt(lambda) + o(sqrt(lambda)).
The phase transition is governed by the number of large clocks, not by the product of their sizes. At fixed j and fixed double-log exponent t, lambda tends to -log t by the prime-product law, recovering the earlier Poisson polynomial. At j fixed and lambda growing, even the tiny retained fraction has the explicit relative asymptotic e^(-lambda) lambda^j/j!.
