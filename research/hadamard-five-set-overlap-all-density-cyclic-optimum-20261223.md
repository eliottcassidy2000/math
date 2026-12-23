# Five equally sized sets have a cyclic all-density overlap optimum

Circular pass 69, directory 000008. Security-computation source methods excluded; independent extremal set geometry extending Shannon's low-total-multiplicity overlap theorem.

Let five labelled k-subsets live on N=5m sites, with 0<=k<=N. Put a=floor(k/m), b=k-am, so total incidence 5k=aN+5b. Then the minimum possible aggregate overlap and the minimum maximum pair overlap are attained simultaneously:
```
min sum_{i<j}|S_i∩S_j| = N binom(a,2)+5ab,
min max_{i<j}|S_i∩S_j| = ceil((N binom(a,2)+5ab)/10).
```
Moreover an optimum can always be rotationally symmetric among the five set labels.

Lower bound: a site appearing in t sets contributes binom(t,2) to aggregate overlap. At fixed total incidence, convexity of that integer function minimizes it when all site multiplicities are a or a+1, with exactly 5b of the larger type. The maximum pair overlap is at least the ceiling of the average across ten pairs.

Construction: group the N physical sites into m orbits of five. For each orbit choose a subset U of the five set labels Z/5; assign its five translates as the membership patterns of the five sites. Such an orbit contributes |U| to every set size. Take m-b orbits with |U|=a and b with |U|=a+1, giving precisely each required k and the lower-bound total overlap. It remains to balance pair overlaps:
- by complementing all memberships, reduce to k<=N/2; pair overlaps change by the same additive constant N-2k (or its negative on return), so the max/total tradeoff is preserved.
- when a=0, use singleton or empty orbits, producing zero overlaps.
- when a=1, singleton orbits contribute zero to pair overlaps; a 2-set orbit contributes one to each pair at one of the two cyclic distances and zero to the other. Split the b 2-set orbits as evenly as possible between cyclic types, giving max ceil(b/2), the lower bound.
- when a=2, every 2-set orbit contributes one unit to one pair type and zero to the other. A 3-set orbit is complement to a 2-set orbit, hence contributes one to BOTH types plus one additional to the chosen type (inclusion-exclusion on five translates). Therefore every pair type starts with baseline b, and each of the m orbits contributes one extra to exactly one type. Balance these choices to get max b+ceil(m/2), equal to the total-average lower bound.
This proves all densities by complement, including all orbits with identical membership at k=0,N. If m is even in the a=2 regime all ten overlaps are exactly equal.

Example N=25,m=5,k=12: a=2,b=2, minimum total overlap45, minimum maximum5. Five-translate orbits produce it without any pair-optimization search. At N=25,k=13, complements give max6. The two pair types are the pentagon and pentagram on five set names; the 3-set type is the complement of its 2-set type. This is an explicit fivefold symmetry beyond the two-multiplicity regime, not just a pairwise average.

Archive: adjacent displacement tests carried register (named cyclic positions), exact marked Walsh-cell mass (coarse overlaps retain a real local budget), antipodal digit-cube CRT support packing (complements retain compatibility). Shannon's general low-density theorem optimizes up to total incidence 2N; this fivefold construction proves the missing high-density regime and simultaneous sharp pair budget for N divisible by five. No quorum/signature analysis.
