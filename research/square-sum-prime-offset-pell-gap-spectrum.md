# Four marked Pell rays: the largest gap is uniform, not independent

Use the [prime-offset phase model](https://github.com/eliottcassidy2000/math/blob/68b88ebc504e7328ab3f78e8b1446e05c49c2983/research/square-sum-prime-offset-first-bridge-hecke-phase-distribution.md) for the 5→18 interface. In one logarithmic unit period R=log(24+5√23), the four starts are ±θ and ±θ−d modulo R, with d=log(36−7√23) and 0<d<R/4. Drop the choice of origin, but keep the cyclic gaps. Define t=2 dist(θ,(R/2)Z), so 0≤t≤R/2. The multiset of gaps, with multiplicity, is exactly
```
{t,t,d−t,R−d−t}       if 0≤t≤d,
{d,d,t−d,R−d−t}       if d≤t≤R/2.
```
A zero gap at an endpoint is interpreted as a coincident pair in the phase model.

Indeed θ→−θ does not change the set, and θ→θ+R/2 rotates it by R/2. Thus take θ=t/2 in [0,R/4]. When t≤d, the sorted representatives are −θ−d, θ−d, −θ, θ. When t≥d they are −θ−d, −θ, θ−d, θ. The wrap gap gives the last term in both cases. In particular the largest gap is always R−d−t: since t≤R/2 and d<R/4 it dominates every other entry.

By the fixed-sector [Hecke equidistribution input](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7D104EEB4C57022750BB614A0FBCD73C/S2050508619000088a.pdf/primes-represented-by-incomplete-norm-forms.pdf#page=11) used in the phase model, t is asymptotically uniform on [0,R/2] over admissible prime offsets. Thus **the longest drought between repeated bridge scales is asymptotically uniform in log coordinates** on [R/2−d,R−d]. In particular the mean logarithmic drought is 3R/4−d. This controls intervals starting at arbitrary phases, as opposed to only the first hit from the prescribed cutoff. The longest gap never reaches R because the two marked rays fit together with nonzero separation d.

The earlier two-slope first-hit law instead reads a prescribed cutoff, which the unordered gap list does not retain. The four rays must not be replaced by independent random starts: two of the four gaps are exactly equal at every prime, and for t≥d their common size is exactly d. A literal numerical echo here is the paired clock architecture: the four marked lifts change their cyclic order at one threshold, but their repeated gap changes from the variable t to the fixed d. This is a fixed-sector limiting distribution, not a shrinking-sector or GRH estimate.
