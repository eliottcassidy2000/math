# Projective product clocks at coprime rank

2026-12-11. [Shannon's affine product](shannon_frobenius_affine_all_rank_product_clock_20261211.md) splits off a scalar coordinate with every permissible first clock. Its projective counterpart also splits, under a precise coprime-rank hypothesis, but the product coordinate loses some clocks supported solely on the base field.

Let q=p^k and E=F_(q^m). Put S=E^*/F_q^*, the Singer cyclic group of order N=[m]_q. For a rank-h linear subspace W take the product Pi(W) in S of all [h]_q projective points of W. Any change of representatives only changes a field product by a scalar, so this is canonical. Scaling W by a in S multiplies Pi(W) by a^[h]_q. Consequently when gcd(h,m)=1 each W has a unique product-one representative up to scaling, and the scaling-invariant family decomposes equivariantly as

    {product-one shapes} times S.

Indeed gcd([h]_q,[m]_q)=[gcd(h,m)]_q, by Euclidean reduction of the geometric sums; the product exponent is therefore a unit on S. Frobenius commutes with the split, and the period of a pair is the lcm of the two periods.

## Exact clock supplied by the projective product

For e|km, set d=gcd(e,k), t=e/d, b=p^d and r=m/t. The product elements fixed under F^e have exact count

    D_e = gcd(N,p^e-1) = [t]_b gcd(b-1,r).                    (1)

Proof: modulo b^t-1, the exponents (k/d)i permute residues in each t-term block of 1+q+...+q^(m-1), since gcd(k/d,t)=1. The sum is therefore congruent to r[t]_b, giving (1). The longest possible exact clock of a fixed product is delta_e=ord_(D_e)(p), with order 1 for D_e=1, achieved by a generator of that fixed subgroup, and every other product clock divides it.

If t>=2 then **delta_e=e**: D_e >= [t]_b > p^(e/2)-1, larger than p^a-1 for any proper divisor a of e. Hence for every stride e not dividing k, any nonempty fixed family of projective charts of coprime rank that is closed under Singer scaling contains a chart of exact first clock e. If e divides k, delta_e is instead ord_(gcd(p^e-1,m))(p); the product coordinate may supply only a shorter clock. Exactly which e are attained in this case is decided by whether there is a fixed shape with first clock f satisfying lcm(f,delta_e)=e. Fixed families split into D_e equally sized product fibers.

Example: with p=2,k=2,m=3,h=2, the projective product supplies exact clock 6 at stride 6 because t=3. This does not contradict the [five marked lines with no first clock 6](kaczynski_singer_exact_projective_clock_rigidity_20261211.md): requiring the line to contain 1 prevents Singer scaling, so that family is not a Cartesian product. At stride 2 on the same field the fixed product count is 3 and delta_2=2. In contrast p=2,k=4,m=3 stride 4 has only three fixed products and their longest clock is 2.

## Primitive marks can shorten a projective clock

Euler's [affine CRT argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796979157908989) also applies to the cyclic projective factor, but with fixed group order D_e, not p^e-1. Write a mark of a fixed product-one shape as g^u for a generator g of S and M=N/D_e. Scaling by g^(Mv) makes every chosen mark primitive iff each corresponding u+Mv is prime to N. A prime dividing M must already avoid all the u's. Otherwise it deletes the relevant residue classes modulo that prime from v. If some local set is empty, there is no admissible scaling. If all sets are nonempty and R is the product of primes at which only zero remains, CRT gives a permissible scalar of maximum divisibility order D_e/R: enforce valuation exactly one if the prime power has exponent at least two, and otherwise take a nonzero admissible residue wherever available. Every other permissible scalar order divides this one. If the shape itself has first clock f, the precise simultaneous primitive-mark and first-chart-clock test is

    lcm(f, ord_(D_e/R)(p)) = e.

For one mark, only the prime 2 can be forced to zero, so R is 1 or 2. When t>=2 there is exactly one parameter regime where dropping this factor can make the maximal product clock shorter: p=3, e=2, k odd, m=2 modulo 4. Indeed for t>=3 the bound [t]_b/2 > b^(t/2)-1 still excludes every proper subclock. For t=2 the relevant divisor is e/2 and D_e/2 is at least b+1 if gcd(b-1,r)>=2. Otherwise a forced loss requires b odd and (b+1)/2 dividing b-1, hence b=3. The regime has D_e=4, delta_e=2, and D_e/2=2 of clock 1. This gives an actual exception to the affine single-mark policy whenever the fixed shape also has clock one and the exponent is odd.

Concrete replay: p=q=3, m=6, h=5, with a primitive root alpha of X^6-X-1. The trace-zero projective hyperplane has 121 projective points. Their product class in the order-364 Singer group is alpha^182; scaling by alpha^182 normalizes the product to one and preserves first clock 1. The normalized shape contains the mark alpha^183. It is already projectively primitive, but every stride-two scaling keeping it primitive has v even because M=91 is odd. Those scalars have order at most two and thus Frobenius clock one. No admissible scaling gives the chart first clock two for this marked point.
