# The critical prime-jump law has almost-sure bilateral exponents (0,1)

For any alpha>0 let mu be the law of S=sum_p B_p (log(p/(p-1)))^alpha with independent B_p of mean 1/p. At mu-almost every x, the left, right, and symmetric local mass exponents all have liminf 0 and limsup 1. Nevertheless **both one-sided density ratios tend to infinity at every small radius**. In particular this is full mu measure, not merely the earlier existence of Cantor sets with the same dimensions. It does not decide Erdős #50 at mu-exceptional points.

Use the prime number theorem and Mertens' product. In particular the mean tail above Y is O(Y^-alpha/log Y). All sums considered are almost surely finite.

## Non-atomicity and the two lower exponents

First mu and every fixed tail are non-atomic. For two independent draws, condition on which Bernoulli indicators differ among the first N available primes and on all other contributions. At the differing primes the signs in the difference are independent fair bits. For m such primes, each exact value of the difference has probability O(1/sqrt(m+1)): the equal-sum sets form an antichain because all jump sizes are positive, so apply Sperner. The number m grows in probability since its mean tends to infinity and its variance is at most its mean. Thus the chance of equal independent draws is zero.

Now strengthen Euler's thin-head construction to both orientations. Fix large A>2/alpha and take a superlacunary sequence N_j, writing Y_j=N_j^A. Require disjoint block events: in (Y_(j-1),N_j] the selected sum of log p is at most C log N_j, and in (N_j,Y_j] no prime is selected. The first has probability bounded below by Markov and E sum log p=O(log N_j), and the second has probability asymptotic to 1/A by Mertens. Choose log N_j so large that the deterministic cost of every prime up to Y_(j-1) is <=log N_j. Thus favorable events happen infinitely often and the entire matching head through Y_j has probability >= c_A N_j^(-C-1)/log N_j.

Let Z_j be the sampled tail after Y_j and H_j its distribution function. Non-atomicity makes H_j(Z_j) uniform. Almost surely eventually:
* H_j(Z_j) lies in [N_j^-1/2,1-N_j^-1/2] by summable exceptions;
* Z_j<h_j/4, where h_j=N_j^(1-alpha A), since tail mean/h_j=O(1/(N_j log Y_j)).
Also the conditional tail probability beyond h_j/2 is O(1/(N_j log Y_j)), deterministically. On the favorable head event, matching that head and resampling the tail therefore places mass at least c N_j^-1/2 times the head probability in *each* half-interval of radius h_j around the sampled point. This bounds both lower exponents by (C+3/2)/(alpha A-1). Let A go to infinity along a countable sequence; both are zero, as is the symmetric exponent. The usual disjoint-ball dimension bound gives a zero-dimensional carrier and hence singularity.

## Almost-sure upper exponent: the finite prime-band stack

Fix epsilon>0. Choose a very small delta>0, a ratio R>(alpha+1)(1+delta)/alpha, and a large fixed integer m. In one test stack put T_i=R^(i-1)T, i=1,...,m, and require **exactly one** selected prime in each [exp(T_i),exp((1+delta)T_i)]. These are disjoint bands; the event has probability bounded below by a positive constant depending only on delta,m. Indeed the total selection odds in each band tend to log(1+delta). Conditional on the event, each chosen prime has probability <=C_delta exp(-T_i), independently, and the other primes are unconstrained.

Two different choices across the stack first differ in some band i. Its contribution differs by >=c exp(-(alpha+1)(1+delta)T_i), by the derivative bound on the jump. Later contributions have total O_m(exp(-alpha T_(i+1))), negligible relative to that gap. Thus the whole sum of these chosen jumps has atom separation >=c exp(-(alpha+1)(1+delta)T_m). At radius h a sufficiently small constant times that quantity, the conditional distribution of the full S has ball mass <=C exp(-sum_i T_i) everywhere: the free other primes merely translate the stack distribution.

Let nu be this conditional law. Fubini gives integral mu(B(x,h)) d nu(x) <=C exp(-sum_i T_i). Choose delta small, R close to (alpha+1)/alpha, and m large enough that
```
sum_i T_i/((alpha+1)(1+delta)T_m)>1-epsilon/2.
```
This is possible since the geometric-sum factor tends to R/(R-1). Markov now shows that, conditional on the test event, the fraction of x with mu(B(x,h))>h^(1-epsilon) is exponentially small in T. Repeat on disjoint test stacks with rapidly growing T. The test events are independent and occur infinitely often, while the errors are summable even without independence. Thus almost surely there are infinitely many radii with symmetric mass <=h^(1-epsilon). Let epsilon decrease to zero. The symmetric upper exponent is at least one, and the upper exponents on either side are at least as large.

## Why neither side can have a finite density on the typical set

A short inverse-distribution argument is useful here. Let F be the continuous distribution function of the singular law and let g be its increasing quantile on (0,1). The pushforward of uniform measure under g is mu, so g sends almost every y into a Lebesgue-null carrier. Consequently g'(y)=0 a.e.: on the subset where a positive derivative has a specified local lower Lipschitz bound, subdivide into short intervals and apply the Lipschitz inverse to the null image; a countable union covers the positive-derivative set.

For a typical y put x=g(y). Apart from the countable endpoints of distribution gaps, both delta_+(h)=F(x+h)-F(x) and delta_-(h)=F(x)-F(x-h) are positive. Since F(x)=y and F is continuous, h<=g(y+2 delta_+(h))-g(y), and likewise h<=g(y)-g(y-2 delta_-(h)). The vanishing derivative of g gives h/delta_±(h)->0. This proves the ordinary all-radius bilateral infinite density and bounds each upper exponent by one. Together with the finite stacks and thin heads it gives the claimed exact oscillation.

Archive prompts: guarded complement Sperner budgets (f0a6e3ff), clone-fiber spacings from autocorrelation (9c8cfea5), and the marked replica collision clock (52c36a0e). They suggested the sign antichain, a gap-protected finite stack, and testing conditional samples against the unconditional law rather than assuming all other heads are absent.
