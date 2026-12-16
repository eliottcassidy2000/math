# Mixed geometric amplitude arcs, and the Artin obstruction to realizing them

For a finite amplitude set A, the [common-start invariant](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) is the least span of a circle arc containing 0 and every 1/2+d u as u varies. When the arithmetic local tests pass, the fixed-set wheel primorial exponent is 1/(3−4δ(A)). The [geometric-prefix calculation](https://github.com/eliottcassidy2000/math/blob/376fcc84d200cd0a39e02205840fdfdefbd10413/research/gilbreath-four-phase-geometric-amplitude-exponent-closed-form.md) treats even constant ratios at least four. The following results separate three issues: varying geometric ratios, the small ratio two, and the actual odd-prime condition.

## A mixed-ratio closed formula

Let d₀=1 and d_(j+1)=q_j d_j, where q_j are even, 4≤Q≤q_j≤2Q−4. Define

    B_i = (1/2) Σ_(j=i)^(r−2) 1/(q_i q_(i+1)···q_j),   B_(r−1)=0.

Then δ({d₀,…,d_(r−1)})=max_i B_i. The minimizing configuration for r>1 is (B_i) or its reflection. In particular the critical amplitude need not be the first one.

Proof. The displayed vector satisfies B_(i+1)=q_i B_i−1/2 and lies in [0,C] for C=1/(2(Q−1)), giving the upper bound. To test an optimal arc of span ℓ≤C, choose real representatives x_i in [−a,b] with a+b=ℓ. Each x_(i+1)−q_i x_i is a half-integer and its magnitude is at most q_iℓ<1, so only ±1/2 are possible. If both signs occur then some input is ≤(b−1/2)/q_i and some is ≥(1/2−a)/q_j. Since both numerators in the separation are positive after the signs are taken into account, their distance is at least (1−ℓ)/max q_j. That would force ℓ≥1/(1+max q_j)>C. Reflect if necessary so every step uses −1/2. If the last mark y is nonnegative, each x_i is B_i plus a nonnegative contribution, giving span at least max B_i. If y is negative, the distance x_i−y is at least B_i, with strict inequality at any positive B_i. Equality forces y=0 in either case.

For example, the ratios (196,256) give δ=257/100352. Interchanging them yields δ=1/392, now achieved at the intermediate amplitude. Both examples use squares coprime to 15, so each local prime passes the stationary test and the arc distinction genuinely transfers to the wheel exponent.

## Base two: a continuous answer that is blocked arithmetically

For {1,2,…,2^(r−1)}, the arc invariant is 0 at r=1, 1/4 at r=2, and 1/3 for every r≥3. Indeed an arc of span <1/3 admits only ±1/2 steps under doubling; using both signs would require span ≥1/3 by the same separation argument. With only one sign the three-mark lower bound is (1−2^(−2))/2=3/8. The alternating representatives ±1/6 satisfy the doubling-and-half-shift recurrence, and together with zero attain span 1/3 for arbitrarily many marks. For two marks there is no sign switch, and the backwards calculation gives 1/4. None of the base-two sets with at least two marks gives an all-wheel four-phase rail for large lengths: residues 0,2,4 already fill the wheel at 3.

## The first prime that can block any geometric prefix is a primitive-root prime

For any integer q≥2 and A={1,q,…,q^(r−1)}, the union {0}∪2A fills some odd-prime wheel precisely when an odd p has ord_p(q)=p−1 and p≤r+1. If p divides q the only amplitude classes are 1 and perhaps zero and the wheel cannot fill. Otherwise multiplication by 2 permutes the units, so filling is exactly the condition that the first r powers exhaust the multiplicative group. At such a p the stationary center fails; any nonstationary center also eventually fails when a single lane is long enough to visit all residues. This gives first obstructed prefix length p_*−1, where p_* is the least odd prime at which q is a primitive root, or no such obstruction if there is no such prime.

In particular squares avoid this obstruction unconditionally. [Artin's primitive-root conjecture](https://doi.org/10.1515/crll.1967.225.209) would imply that every positive nonsquare base eventually encounters it. For bases coprime to 15, the [common-start theorem](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) supplies the wheel exponent in the prefixes with no obstruction. The Artin converse is conditional; none of these statements realizes the offsets as runs of consecutive primes.
