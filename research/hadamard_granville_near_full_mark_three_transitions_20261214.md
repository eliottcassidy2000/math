# Near a full wheel mark: where rare deletions overtake the Fourier harmonic

Use the [Bernoulli-thinned wrapped Gaussian](https://github.com/eliottcassidy2000/math/commit/28b093de8e443041828d57ffb0d9df6808cd4dda), as a limiting profile, not as a uniform approximation of finite sieve endpoints. Let a be the Gaussian lattice spacing, eta=1−e the surviving fraction, and u be uniform in [0,1). With independent deletion indicators D_j of mean e, the likelihood relative to uniform is
     
    S = a/(1−e) sum_j (1−D_j) phi(a(j+u)).

Set w=exp(−2pi²/a²) and let a->0, e->0. The fully marked Fourier error and the deletion error cross at e comparable to w, on the exponentially small scale, not at the point of Gaussian many-deletion fluctuations.

1. If e/w->c in [0,infinity), then
     
       TV/w -> (c + int_0^1 |c+2 cos(2pi u)| du)/2.
     
   For c>=2 this equals c. At c=0 it is 2/pi. For e/w->infinity but e/a->0, TV~e.

2. If e/a->t in (0,infinity), then TV/a -> t F(t), with F the [unmarked Poisson profile](https://github.com/eliottcassidy2000/math/commit/c4c53d0cb9ac8808e4dd9942c8487cd5ca07d3dd) parametrized by intensity. Here the missing sites, not the surviving ones, converge to Poisson arrivals.

3. If e/a->infinity, then TV~sqrt(a e)/(2pi^(3/4)), from the centered Gaussian fluctuation of many deleted sites.

## Check of the first transition

Write G=a sum phi=1+2w cos(2pi u)+O(w^4) by Poisson summation, and Y=a sum D_j phi. Then (1−e)(S−1)=G−1+e−Y, with E Y=e after averaging u. For a real x and y>=0 the exact identity is |x−y|=|x|+y−2min(x_+,y). In the first regime x=G−1+e=O(w). The clipping term is o(w): on any fixed spatial [-K,K] the chance of a deletion is O_K(e/a)=o(1), and outside it the averaged expected Y is e times the Gaussian tail. Then let K grow. The same reasoning with w replaced by e proves TV~e for w≪e≪a. Thus typical fibers shift upward by e while rare deleted sites supply the other half of the mean absolute loss.

## The next two transitions

For e/a->t>0, under a deterministic lattice phase the deleted site process converges by elementary independent Bernoulli counting on disjoint intervals to the rate-t Poisson process. Uniform bounded second moments over phases give convergence of the weighted sum after truncating in space; the Gaussian tail has small first moment. Divide the exact identity for S−1 by a to obtain the second formula. For e/a->infinity use the conditional triangular-array CLT: maximum deletion summand is O(a), variance of Y is asymptotic to a e/(2sqrt(pi)) uniformly in phase, and the ratio of the maximum summand to the standard deviation tends to zero. Conditional mean eG and the Fourier oscillation are already accounted for, so mean absolute convergence yields the third formula.
