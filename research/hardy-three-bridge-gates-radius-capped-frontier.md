# Exact three-gate tradeoff under a cap on the worst detour

[Hadamard](https://github.com/eliottcassidy2000/math/blob/60e533e23088578306b8d60b6a09bb7a48dac7a3/research/hadamard-gold32-three-gate-stochastic-order-break.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/d703ad13cfac3918b0857577cad6f10139772af6/research/gauss-three-bridge-gates-no-detour-versus-radius.md) show that three gates can trade no-detour probability against a large-detour tail. Here is the exact frontier if the worst detour is capped. This is the abstract independent comparison-face model; a mismatch costs two extra swaps.

For three distinct gates in m≥2 binary coordinates, let c be the number of common coordinates and n₁≤n₂≤n₃ the counts of the types where gate i is the singleton. Set s=n₁+n₂+n₃=m−c. The exact worst mismatch distance from a face to the nearest gate is

    ρ = c + floor((s+n₁)/2).

Given integer cap R, no bank is feasible if R<floor(m/2). Otherwise the unique best type profile for maximizing the chance of **zero** detour, up to gate/coordinate relabeling and coordinate complements, is

    c=0, a=min(floor(m/3), 2R+1−m),
    (n₁,n₂,n₃)=(a, floor((m−a)/2), ceil((m−a)/2)).

For instance, on six bits the smallest possible worst detour is six swaps. With this cap the optimal triple has types (1,2,3), covers 1795/4096 endpoint draws with zero detour, and **contains no antipodal pair**. The best antipodal triple (0,3,3) covers 1755/4096 under the same cap. Relaxing the cap to eight swaps permits the balanced (2,2,2) design, covering 1819/4096.

## Proof of the exact radius

A full-assignment face can maximize mismatch, since fixing previously free coordinates cannot lower any gate distance. All c common coordinates can oppose the gates. In the s split coordinates the two most distant gates are separated by s−n₁. For every assignment, their distances sum to at most 2s−(s−n₁)=s+n₁, giving the upper bound.

For attainment let k_i be the number of type-i coordinates set to the singleton value, and K=Σk_i. The distances on the split coordinates are K+n_i−2k_i. Choose k₁=n₁ and k_i=ceil((n_i+n₁)/2) for i=2,3. If h is the number of these latter two ceilings that round up, the type-i distance is (s+n₁)/2+h/2 minus one for a rounded-up type. Taking the minimum gives floor((s+n₁)/2) in each case h=0,1,2. All k_i are feasible.

## Proof of the constrained optimum

Splitting a common coordinate reduces c by one, increases s by one, and raises n₁ by at most one, so the exact radius cannot increase. The probability of zero detour increases strictly by the inclusion-exclusion argument in the linked sources. Hence an optimum for any feasible cap uses no common coordinates. Its minimum count must satisfy n₁≤2R+1−m. For fixed n₁, the no-detour objective is to minimize Σ(3/2)^{n_i}, so the other counts must balance. If n₁ is below both the cap-imposed bound and floor(m/3), the largest count exceeds it by at least two; moving one coordinate from largest to smallest strictly improves the objective and preserves feasibility. This gives the unique profile. At the minimum feasible cap at least two type counts are positive; the three gates are distinct.


The same cap-optimal profile **also uniquely minimizes expected detour**. Apply [Hadamard's mean formula](https://github.com/eliottcassidy2000/math/blob/2a4f03908082662d453622ba8846bee2ba7b6852/research/hadamard-gold32-three-gate-exact-mean-optimum.md): it decreases strictly when a constant column is split (two pair distances increase), and for split columns the sum of strictly concave functions of distances m−nᵢ increases under exactly the two balancing transfers used above. Thus two different objectives pick the same cap-constrained design despite the absence of a universal stochastic optimum.

## Exact finite audit

For m=2 through 12, tested all 350 ordered-as-sorted profiles with optional common coordinates. For each profile constructed the three gate strings by allocating consecutive disjoint intervals of n_i bits for the singleton values. Enumerating every full assignment reproduced the radius. For each of the 23 caps from floor(m/2) through floor(2m/3), inclusion-exclusion with integer denominator 4^m selected exactly the theorem's profile. The main argument above is all-dimensional.

## Biased activity separates the two objectives

Independently, [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/625d2e77eaf81f731ecff7ead0bdb5e321c92f7a/abstract-concepts/gold32-three-gate-mean-worst-pareto-frontier.md) gets the radius-capped mean law, and [Gauss](https://github.com/eliottcassidy2000/math/blob/a559a2dc7c21da646339d25fd5f675b7f49dcabd/research/gauss-three-gate-covering-radius-diameter.md) gets the radius from the diameter. The **zero-detour** optimum at each cap is independent of activity. Let each coordinate be fixed with probability q∈(0,1), then equally likely to be 0 or 1 when fixed. Write u=1−q/2 and v=1−q. For a constant coordinate, conditional on the other coordinates allowing at least one gate, a fixed bad bit kills all gates with probability q/2. A split column never increases that probability and strictly improves it when all other coordinates are free (positive probability). The radius cap remains feasible by the same proof as before. With c=0 the no-detour probability is 3u^m−v^m[Σ(u/v)^{n_i}−1]. Since u/v>1, the same strictly convex transfers select the same unique profile at every q. More generally the conditional comparison using the nearest-cost gates shows splitting constant columns stochastically improves detour at all tails: the minimum cost can increase by at most one, and does so with probability q/2 if all currently nearest gates share one bit, and zero if they do not.

The **mean** law does not survive every bias. In three bits, for q∈(0,1) the only candidates after splitting common columns are (1,1,1) and (0,1,2). For d differing coordinates, write f_q(d) for expected absolute displacement of a symmetric walk with steps ±1 each of probability q/2 and step 0 otherwise. Then f_q(d+1)−f_q(d)=q·Pr(S_d=0). Complementing the face and using the three-cost range identity gives expected extra swaps q·m−½Σf_q(d_ij). The antipodal profile has distances (1,2,3), the balanced one (2,2,2). Their mean difference (balanced minus antipodal) is **q²(3q−2)/4**, using Pr(S₁=0)=1−q and Pr(S₂=0)=(1−q)²+q²/2. Therefore the mean winner switches exactly at q=2/3; for q>2/3 the antipodal profile is strictly better in mean despite remaining strictly worse for probability of *any* detour. This is a different crossover from the higher-tail comparison in [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/daf6ef39cfc287f3452d4f40ba14e40ba3a9f09a/abstract-concepts/four-bit-three-gate-detour-arbitrary-activity.md).

## The crossover is the universal concavity threshold

The fair-activity mean balancing proof extends to **every q≤2/3, in all dimensions and at all caps** (strict uniqueness for 0<q<2/3). Above that threshold it cannot be universal, by the three-bit example. To see this, let p_d=Pr(S_d=0) for the lazy walk above. Concavity of f_q on the integers is precisely p_d≥p_(d+1). Fourier inversion gives p_d−p_(d+1)=E[X^d(1−X)] for X=1−q+q cos Θ and Θ uniform on [0,2π]. Even d always gives a positive difference for 0<q<1, and q≤1/2 gives nonnegative X.

For 1/2<q<1 put h=2q−1. The weighted density of X in this expectation is proportional to w(x)=√((1−x)/(h+x)) on [−h,1]. For odd d, reflect the negative half: the moment on [0,1] has signed weight w(u)−w(−u)<0 for 0<u<h and weight w(u)>0 for h<u<1. Dividing by no variable factors, multiplying the d-th moment's integrand by u² to obtain the (d+2)-th increases the result relative to multiplying by h²: on the negative part u²<h² and on the positive part u²>h². Thus once an odd difference is nonnegative, every later odd difference is strictly positive. The first one is p₁−p₂=q(1−3q/2). It follows that f_q is discretely concave for all d exactly when q≤2/3. This argument also shows that for each 2/3<q<1 the negative odd differences form an initial run, with at most one intervening equality before the positive differences; eventual positivity follows by comparing any positive subinterval bounded away from h against the h^d bound on the negative part. This is a law for the expected-detour objective, not a claim about simultaneous optimization of every tail.
