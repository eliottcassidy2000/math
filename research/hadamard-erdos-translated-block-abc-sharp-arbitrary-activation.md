# Conditional sharpness of the translated-block reciprocal carrier, including partial activation

This is a carrier-specific theorem under ordinary abc, not a proof of abc, nor of an unrestricted powerful-moment maximum. It develops [Heraclitus's selective activation](https://github.com/eliottcassidy2000/math/blob/6e1e5b0a5bc55379a5b15aec309605030196193b/research/heraclitus-erdos-five-site-activated-reciprocal-faces-twenty-thirteenths.md), and resolves the all-height transfer gap in Parmenides's Pell proposal. The square-AP and Pythagorean families of the other agents are different carriers (and exceed this bound at some n).

For fixed distinct integer shifts c_1,...,c_n, fix n>=5, put f_i=t+c_i>0, P=prod f_i, and use the n sites gP/f_i, translated by their minimum, with arbitrary positive integer g and range X. For the consecutive shifts 0,...,n-1, we prove

    max within this carrier A_n >= X^(beta_n-o(1)) unconditionally,
    max within this carrier A_n <= X^(beta_n+o(1)) conditional on abc,

where beta_n=(n-2)/2+(n-4)/(6(n-2)). In particular beta_5=14/9, beta_6=25/12. The upper bound holds for any fixed distinct integer shifts, whether or not the Pell lower construction is available. The common scalar can be chosen freely, including *partial* first-depth activation.

## The local price contains a genuine one-depth intermediate

Write alpha=(n-3)/2, gamma=(n-2)/2. At a prime p not dividing any fixed nonzero shift difference, at most one f_i has positive depth v. If v>=1, the valuation tree of the sites has common trunk h=v_p(g), then a unique cluster of n-1 labels of extra depth v; the tree splits immediately after this. If v=0, all sites split immediately after depth h. For large p the logarithm of the normalized critical moment (in units log p) has the following leading profile, with multiplicative bounded constants independent of h,v:

| v | h=0 | h=1 | h>=2 |
|---|---|---|---|
| v>=2 | alpha v | alpha(v+1) | gamma h + alpha v |
| v=1 | 0 | 2alpha | gamma h + alpha |
| v=0 | 0 | 0 | gamma h |

Proof: the deep cluster ball has mass p^-(h+v). Its n-1 coordinates contribute p^((n-1)(h+v)/2) if h+v>=2; the last coordinate contributes p^(h/2) only if h>=2. The highest exponent is at the deepest cluster shell (unless no coordinate has met its exponent-2 threshold, giving scale one). Upper bounds follow by summing the increasing geometric common and cluster shell series, and then the decreasing geometrical singleton tails. Since alpha,gamma>0, the ratios give bounded constants independent of depths for p>=2. When h=1,v=0 the weights at common depth one are all one. The v=1,h=0 formula is important; a depth-one clique does not earn the formal untruncated reward.

The exceptional primes (dividing a fixed difference) have bounded overlap except for a single arbitrarily deep f_i. More precisely all other v_p(f_j) are bounded by the largest fixed difference valuation. A direct calculation of the site differences g(f_j-f_i)P/(f_i f_j) shows their common depth differs from h by a bounded amount, their unique large cluster depth differs from h+v by a bounded amount, all other branching has bounded length. The same bound on geometric shells applies, changing the per-prime log cost only by O(1) since these primes are fixed. The normalization over inactive primes converges to a fixed positive product: all depth-2 supports are disjoint, so the normalized factor is (1+n(M_p-1))/M_p^n. Active-prime multiplicative constants contribute O(omega(gP))=O(log X/loglog X), uniformly in the physical height, because g*t^(n-2)=Theta(X) for a configuration whose span equals X.

For each p dividing exactly once into the product outside the exceptional set, partition its log p into S0,S1,S2 according as h=0,1,>=2; write S=S0+S1+S2 for the total log exponent-one mass. Small-prime first-power differences affect this sum only by O(1). Taking logs gives the uniform upper budget

    log A_n <= gamma log g + alpha n log t - alpha S0 - (1/2)S1 + o(log X).
    log X = log g + (n-2)log t + O(1),
    log g >= S1 + 2 S2.

The coefficient 1/2 on S1 is the partial-activation term missing from a price that treats every h<2 as identical. (Dropping any loss at h=1,v>=2 or h=1,v=0 is an upper relaxation.)

## Why ordinary abc implies the necessary simple-prime mass

The known Granville--Langevin consequence of abc is rad(prod_i(t+c_i))>=t^(n-1-o(1)); see e.g. [Luca--Pomerance, On the radical of a perfect number](https://math.dartmouth.edu/~carlp/LucaPomeranceNYJM.pdf), which uses it for squarefree polynomials. For these rational shifts one can prove it directly without invoking general Belyi theory:

First map the finite marked roots -c_i affinely into [0,1], including 0 and 1. Whenever an interior marked value is rational a/(a+b) with positive integers a,b, postcompose by
    H(z)=z^a(1-z)^b / [(a/(a+b))^a (b/(a+b))^b].
This maps [0,1] to itself. The only critical values of H are in {0,1}, and it merges the two endpoints into 0 while sending the selected interior value to 1. The marked image set strictly shrinks until all marks lie over 0 or 1. The composite polynomial F has critical values in {0,1}, rational coefficients, degree d, and F(F-1) has exactly d+1 distinct roots because the d-1 zeros of F' count precisely the total ramification excess in the two fibers. Remove the n marked linear factors from its squarefree part; the remainder has degree d+1-n. Clear the fixed denominator of F and apply ordinary abc to the numerator and its complement to that denominator (their gcd divides the denominator). Their radical is bounded by a constant times rad(prod_i(t+c_i))*O(t^(d+1-n)). Since the integer height is Theta(t^d), choosing abc's epsilon sufficiently small proves the stated radical lower bound.

If N=prod f_i, and S is the log of its exponent-one prime product, rad(N)^2<=N exp(S). Since N=Theta(t^n), abc forces S>=(n-2-o(1))log t. This is precisely the original #367/#935 powerful-block constraint expressed in activation coordinates.

## Optimization and attainment

Put delta=(n-4)/(6(n-2)). Subtract gamma log X from the upper budget. The remaining term is at most

    ((n-4)/2)log t - alpha S0 - S1/2 + o(log X).

But the height lower bound is
    log X >= (n-2)log t+S1+2S2+O(1)
           >=3(n-2)log t -2S0-S1-o(log X).
Multiplying by delta and using alpha>=2delta and 1/2>=delta gives the conditional bound beta_n=gamma+delta. This proves no arbitrary common scaling, including the partial depth-one choice, can exceed the stated exponent in this carrier under abc.

For the lower bound choose t=8y², t+1=x² from x²-8y²=1. These two consecutive integers are both powerful. Restrict to a fixed positive-unit Pell progression congruent to one fixed solution modulo sufficiently high powers of the finite exceptional primes, so all exceptional valuations of f_i remain bounded. Consecutive t in the progression have bounded ratio. Let g be the square of the exponent-one part of P outside exceptional primes. Then S<= (n-2)log t+O(1), and the local lower profile gives
    log A_n >= alpha n log t + (n-2)S - o(log t)
              = gamma log H + ((n-4)/2)log t - o(log t),
    H=Theta(t^(n-2) exp(2S)).
For every sufficiently large target X choose Pell t comparable to c X^(1/[3(n-2)]) with a fixed sufficiently small c, so H<=X. Do not assume the actual successive H have bounded ratio (they need not). Instead multiply this one configuration by 2^ell so its span is in (X/2,X]. At the fixed prime 2 the unscaled valuations were bounded, and the new common trunk contributes at least 2^(gamma ell) times a fixed positive constant, by the ball with all valuations at least ell. Odd-prime factors are unchanged. Thus log A_n >= gamma log X + (n-4)/(6(n-2))log X - o(log X) at *every* large X. This fills the physical height gap without imposing a condition on the fluctuating activation inventory.

## Three older mechanisms
* [THM-4839 Klein-four Belyi/Pythagorean Frey bridge](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/01-canon/theorems/THM-4839-unit-cayley-graphs-toroidal-maps-petersen-klein-four-belyi-pythagorean-frey.md) suggests retaining the actual finite branch passport; the rational-polynomial construction here maps every marked root and controls all ramification.
* [MRB minimum radical carrier](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/05-knowledge/results/mrb_minimum_radical_carrier_20261210.md) distinguishes prime-support loss from exponent-information loss; the analogous separate read is S0,S1,S2, not merely the radical.
* [Pell prime-step cyclotomic norm sandwiches](https://github.com/eliottcassidy2000/math/blob/deab7253089429f9c629d4569b3b25c2365cce6d/05-knowledge/results/pell_prime_sandwich_cyclotomic_norms_and_dyadic_overlap_20261210.md) warns that a dyadic overlap has to be priced in the same frame. Here the final dyadic scaling is an actual common multiplier with an exact common-trunk gain.

The conditional ceiling uses a known abc consequence, not an asserted new proof of abc. The new part is the partial-depth price and matching all-height lower construction for this translated reciprocal carrier.
