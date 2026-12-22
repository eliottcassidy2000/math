# Arbitrary fault distance on an infinite odd-clock length progression

Hardy's all-length distance-five result and our earlier width-three result suggest stacking disjoint spanning cycles. There is a uniform modular construction at **every fault distance d>=2** on an explicit infinite sequence of lengths, without a cut search. It is not the full all-length frontier.

For k>=2, set b=2k+1. On each block [jb,(j+1)b-1], list the integer representatives jb+(rk mod b) for r=0,...,b-1. Since gcd(k,b)=1 this is a permutation. Each consecutive jump within a block has absolute length k or k+1, and the last site is jb+b-k. Its jump to the first site of the next block (or the trusted endpoint L) is k. Hence if b|L these block permutations form one physical path from 0 to L; after endpoint fusion it is a Hamilton cycle, using only widths k,k+1. It contributes at least two to every nontrivial cut.

For even d=2r, start with the length-one cycle, and add the modular cycles for k=2,4,...,2r-2. Their width bands are pairwise disjoint. Choose L>d and divisible by all 2k+1 (i.e. lcm(5,9,13,...,2d-3)). The resulting bank has rL=dL/2 reads of max width d-1 and min cut exactly d.

For odd d>=3, start with the all-length [Weil distance-three bank](https://github.com/eliottcassidy2000/math/blob/ccd134338d6ea05b6e9ba1f907ae68550aff78b2/research/weil-gilbreath-trusted-span-all-length-short-interval-optimum.md) using widths one and two. Add modular cycles for k=3,5,...,d-2. Choose L>d divisible by lcm(7,11,15,...,2d-3). The count is ceil(3L/2)+(d-3)L/2=ceil(dL/2), min cut exactly d, max width d-1. Empty lcm is 1. This proves both optimalities on unrestricted positive tapes, by the singleton directions in Weil's cut chamber: each quotient vertex needs degree >=d and site 1 has at most W+1 available incident physical reads at width W. For actual primes it gives sufficiency, and necessity when singleton witnesses exist. A nonuniform primitive cycle pack at lengths outside the progression is still needed.

The explicit synchronization for d=6,7,8,9 is respectively L divisible by 45,77,585,1155. These integers reflect compatible distinct odd multiplication clocks, rather than a cutoff or a numerical coincidence. d=4,5 already have stronger all-length constructions.

## Three archive draws
- [November odd multiplication-table signed carries](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/odd_tables_signed_carries_20261111/SYNTHESIS.md) retains both modular phase and actual integer translation. Here the wrap from rk mod b to (r+1)k mod b is precisely the choice between jump +k and -(k+1); the external carry is +k.
- [July LCM witness denominator family](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/04-computation/lcm_witness_denominator_macmini_20260703.py) uses a single lcm to synchronize every old lonely-runner blocker. Here it synchronizes every complete odd-clock cycle, with the opposite purpose: furnishing a jointly valid witness.
- [December curried Euler/Zeckendorf seam](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) distinguishes freely reusable digits from constrained adjoining endpoints. Each modular block can be reused only after checking the end port; that check is the exact jump k above, rather than assuming a cycle can be translated freely.

No new claim about infinite Gilbreath leading wall.
