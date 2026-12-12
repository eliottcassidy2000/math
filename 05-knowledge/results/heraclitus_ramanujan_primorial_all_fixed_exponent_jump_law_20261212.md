# Every fixed primorial exponent has the same atomic jump law up to a rough-factor multiplier

Fix 0<alpha<1, put y=L^alpha, and condition on a unit residue modulo the primorial through y. As in [Hardy's semiprime calculation](https://github.com/eliottcassidy2000/math/commit/cd65961946733cae5068df862e0509d6b9173f95), let X be the centered Ramanujan truncation in the complete-period distribution. Extend the [prime-only jump law](https://github.com/eliottcassidy2000/math/commit/0e5a3e9cf8d319b9b3293f3c36844a61034a9eaf) to all fixed alpha:

    log L E f(X) -> W(alpha) integral_1^infinity f(m(u)) du/u

for continuous compactly supported tests away from zero, with m(u)=sum_(d<=u) mu(d)/d. Also sqrt(log L) X -> 0 in probability and log L Var(X) -> W(alpha) C, where C=integral m(u)^2 du/u. The multiplier is the sum of the contributions w_k over allowed numbers k of distinct large prime factors. Explicitly w_1=1, and w_k is the integral of 1/(beta_1 ... beta_k) in d beta_1 ... d beta_(k-1) over

    alpha <= beta_1 <= ... <= beta_(k-1) <= beta_k,
    beta_k = 1 - sum_(i<k) beta_i.

An empty or zero-volume region contributes zero. Thus for 1/3<alpha<1/2, W=1+log((1-alpha)/alpha), agreeing with Hardy. At alpha=1/4, the triple-prime correction is about 0.147221 and W about 2.245833. It is the *weights* that change: the possible nonzero atom locations are the same harmonic Möbius values as before.

## Counting rough denominators

Write R for the integers <=L with all prime factors >y. Such integers have at most K=ceil(1/alpha) factors counted with multiplicity. Their total reciprocal mass is bounded in L by summing products of the bounded reciprocal prime mass. In any fixed-width multiplicative interval [T/a,T] with a>1 fixed, the nonunit elements of R have reciprocal mass O_(alpha,a)(1/log L), uniformly in T<=L. Indeed for each possible factor count, fix all but one prime and sum the remaining prime in its resulting interval, intersected with (y,L]. The prime number theorem upper bound gives O_(alpha,a)(1/log L); summing the other reciprocal factors costs bounded mass. Elements divisible by any prime square have total reciprocal mass O_alpha(1/y), by first summing 1/p^2 and then the remaining factors.

For e in [L/t,L/s] with fixed 1<=s<t, the reciprocal mass of squarefree e with k factors, after multiplication by log L, tends to w_k log(t/s). For k=1 this is the proportional-interval prime number theorem. For k>1, fix the smaller k-1 primes in increasing order and write their product as d. The last prime lies in [L/(td),L/(sd)], must exceed the preceding primes and must exceed y. On compact subsets away from the boundary beta_k=beta_(k-1) or beta_k=alpha, the restriction either includes the entire interval or none of it for sufficiently large L. Where it includes it, the last prime has reciprocal mass (log(t/s)+o(1))/(beta_k log L), uniformly since its size tends to infinity at least as a fixed power of L. For the remaining k-1 prime measures, reciprocal weight at exponent beta converges to d beta/beta on [alpha,1], by partial summation. Their product measures converge too. Discarded boundary boxes can have arbitrarily small limiting mass, using the uniform last-prime bound after multiplying by log L. This proves the integral for every bin and then for step tests in u=L/e on fixed compact intervals.

## Orthogonal variance and the tail

Use the exact orthogonal Fourier decomposition of the preceding notes:
X=sum_{1<e in R} m_y(L/e) c_e(h)/e, where m_y sums mu(d)/d over d dividing Q. Distinct reduced denominators are orthogonal, of squared norms phi(e)/e^2. The convolution identity from Hardy gives

    m_y(u) = sum_(j<=u, j in R) m(u/j)/j.

Here the primorial is the same for all u and the squarefree divisors of Q are precisely the squarefree y-smooth integers. The nonunit j terms, grouped into dyadic bins of u/j, have uniform error O_alpha(loglog L/log L) by the rough-bin estimate and the harmonic Möbius bound from [Ramaré and Zuniga-Alterman](https://arxiv.org/abs/2408.05969). Replacing m_y by m changes X by an L^2 error whose square is o(1/log L), since the total reciprocal mass of R is bounded. Likewise discarding denominators with any repeated prime factor costs O_alpha(1/y) in squared L^2 error after this replacement. Let X_A be the remaining sum over e>=L/A, for fixed A>1. Dyadic bins in L/e and |m(u)|=O(1/log(2u)) give

    limsup log L E|X-X_A|^2 = O_alpha(1/log(2A)).

The compact reciprocal measure calculation with test m(u)^2 gives the variance limit, since phi(e)/e = 1+O_alpha(1/y) on all the retained denominators.

## One rare hit at a time, despite shared factors

For squarefree rough e, c_e(h)/e=product_(p|e) (I_p-1/p), where I_p are independent Bernoulli(1/p) under CRT. Replace these products in X_A by the raw hits H_e=product_(p|e) I_p, without additional centering. For each proper subset d of a denominator's primes, let d also denote their product, including d=1. The absolute coefficients of the corresponding monomial product_(p|d) I_p, summed over possible complementary factors, are bounded by O_(alpha,A)(1/log L), because every complementary factor product is nonunit and lies in [L/(Ad),L/d]. It follows that the absolute replacement error is bounded by O_(alpha,A)((1+J)^K/log L), with J the number of rough primes dividing h. All fixed moments of J are bounded uniformly: its exponential moments are bounded by the Bernoulli product with bounded mean. Thus the replacement error has squared L^2 norm O_(alpha,A)(1/log^2 L).

The total expected number of raw hits in the shell is O_(alpha,A)(1/log L). Their pair intersections have total probability O_(alpha,A)(1/log^2 L), not just for disjoint primes. For two distinct denominators let d be the product of their shared primes. Neither denominator can divide the other once y>A, since their ratio would then exceed A. The two leftover products are therefore nonunit. Conditional on d both leftover reciprocal sums in [L/(Ad),L/d] are O_(alpha,A)(1/log L); disjointness of the two leftover prime sets makes their product the correct intersection weight. Sum over d, including d=1, with bounded total reciprocal mass. A union bound now shows that with error O_(alpha,A)(1/log^2 L) exactly one raw hit accounts for all nonzero events, and any given hit at e has unconditional weight 1/e.

For a smooth compact test vanishing near 0, this yields the truncated rare-jump measure, by the shell reciprocal calculation. To pass from the raw sum to X, use the following elementary bound, which does not assume the discarded Fourier terms are independent of the shell. If the additive error is <=delta and the test can change, the raw sum is a fixed positive distance away from zero (take delta smaller than half the distance of the support from 0). Such a raw event has probability O_(alpha)(1/log L), uniformly in A for this purpose: its second moment is at most O_alpha(1/log L)+O_(alpha,A)(1/log^2 L), using the orthogonal shell variance and the replacement error just proved. The variation of the smooth test in this event is O(delta). On larger errors use Chebyshev, costing O_alpha(1/(delta^2 log(2A))) after multiplying by log L. Let A tend to infinity and then delta to zero. Uniform approximation extends the result to continuous compact tests away from zero. At the sqrt(log L) scale the raw shell vanishes with probability tending to one for each fixed A, so the analogous Chebyshev argument gives convergence to zero in probability.

## Triple-prime numerical control

At alpha=1/4 the only positive-volume terms are k=1,2,3. Integrating the last variable in the k=3 term first gives
w_3 = integral_(1/4 to 1/3) log((1-2b)/b)/(b(1-b)) db.
This is an exact expression, independent of the approximate constant C.
```js
const a=1/4,N=100000;
let z=0;
for(let i=0;i<N;i++){
 const b=a+(i+0.5)*(1/3-a)/N;
 z+=Math.log((1-2*b)/b)/(b*(1-b));
}
const w3=z*(1/3-a)/N;
console.log({w3,W:1+Math.log(3)+w3});
```

Scope: alpha is fixed. This does not claim a limit when the number of rough factors grows with L, nor on short integer intervals.
