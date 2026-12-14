# The far-prime plateau breaks at four and splits again at five

Build on [Hadamard's one-, two-, and three-prime plateau](https://github.com/eliottcassidy2000/math/commit/47c0913fc3371a93215dc008572cce80eece04e2). Start with the odd wheel through 23. Adjoin k distinct primes all at least 29. The new maximal **physical** gap, and its multiplicity in one new wheel period, are exactly:

| k | Extra primes present | Max physical gap | Occurrences per period |
|---:|:---|---:|---:|
|4|both 29 and 31|74|2|
|4|otherwise|72|48|
|5|31 (regardless of 29)|90|48|
|5|29 but no 31|78|1200|
|5|neither 29 nor 31|78|720|

Thus the threshold for indefinitely repeating a marked template can depend on the actual labels as soon as the fourth prime enters. With five primes, 29 can change the *frequency* of the largest hole without changing its size. All ten marked templates pass the larger prime tests (their 39 offsets need checking only at 29,31,37 beyond the base wheel), and their own gaps lie below these caps. Repeating any marked wheel location at the new wheel period realizes indefinite wheel packing at the maximum gap; below it, the periodic largest hole obstructs indefinite packing. This does not assert prime realization.

## What the scan certifies

Use half-coordinates throughout the computation. Direct cyclic enumeration of old lengths through eight gives maximal spans \(20,23,29,33,36,39,45,47\) and multiplicities \(12,2,1,4,2,6,4,4\). If a new gap deletes more than k old sites, at least one marked prime must delete two, so its interior must span at least 29. Retain only those repeated-deletion candidates, plus the old maximum at length k+1. Shorter old intervals cannot surpass the latter.

For any candidate deletion run, a new prime can delete just one of the residue classes of its internal sites. For an endpoint-safe gap that class must avoid both ends. A repeated deletion class of size s uses one prime and can save s−1 slots relative to distinct singleton primes; when classes intersect, count their **union**, not their individual savings. Use that rule first with unrestricted labels and no endpoint restriction to bound the possible length:
- With four primes no seven-site deletion run is possible. The only old gap shape of span ≥36 using more than four deletions is the span-37 \((3,1,14,1,14,1,3)\). Its six interior sites require one double deletion by 29, one by 31 and two other primes; there are two assignments for the remaining sites.
- With five primes, before checking endpoints, 108 internal gap shapes can occur for seven deleted sites. Joining their six-gap words along five gaps gives only fifteen candidate eight-site words. Just one can have its sites deleted by five primes: \((3,1,14,1,14,1,3)\), now the **internal** gap shape. It cannot overlap a copy of itself in six consecutive gaps, so nine deleted sites are impossible. Its unique old occurrence has adjacent exterior gaps 2 and 2, giving full span 41. For five primes the only achievable span-45 shapes are \((6,15,4,2,1,9,8)\) and its reverse. In both, the extra two-site hit comes from 31. They give 24 assignments each. Without 31, the maximum is 39.

## Count two-wheel lifts without scanning the enlarged period

Let the endpoint offsets be 0 and T, and I the set of interior old-unit offsets of a candidate interval. For a set P of new primes, its exact lift multiplicity is
```
  sum over J ⊆ I  (-1)^|J|  product over p in P (p - |({0,T} ∪ J) mod p|).
```
Indeed, CRT makes the phase selection independent by prime, and inclusion-exclusion imposes that no interior site survives. This formula handles multiple primes deleting the same site and overlapping deletions, without attributing a site to an arbitrarily chosen prime. It is also a reduction in the prime-label coordinate: a prime larger than the candidate span behaves as a generic far label for whether any lift is possible. At the maxima, each far label must take one still-uncovered internal site. With neither 29 nor 31, the six span-39 intervals with five internal sites contribute 5! lifts each. With 29 and no 31, those same lifts remain, and **twenty additional span-39 intervals with six internal sites** each admit a double hit by 29 and 4! assignments of the other sites. This is the extra 480 lifts; it is not slack at the original six intervals. When 31 is present, the two span-45 shapes each have six internal sites and a required double hit by 31, again leaving 4! assignments each. For four primes, the two span-36 shapes contribute 4! apiece, or the unique span-37 shape uses the forced double hits by 29 and 31 and has 2! remaining assignments. The replay checks all small-prime label subsets.

[Standalone replay](../04-computation/gilbreath_four_five_extra_prime_wheel_plateau_20261214.js) runs one base-wheel scan, short finite joins, and the exact CRT lift polynomial.

Archive moves drawn for this pass: [Lonely Runner endpoint energy](https://github.com/eliottcassidy2000/math/commit/7ea10b8c55ed0ef8d1b0ccff719b678adee12ffa) warns against adding mutually overlapping charges; [level-11 signed dessin](https://github.com/eliottcassidy2000/math/commit/073528e6ff43a5fa68ace56d5c0c7ebbdedc711d) suggests keeping the actual seam addresses; [Fibonacci–Petersen rank readings](https://github.com/eliottcassidy2000/math/commit/534f76cfbc630c2a3d49af11328775f4256701b0) suggest testing separately what the period, the largest gap, and the multiplicity still remember.
