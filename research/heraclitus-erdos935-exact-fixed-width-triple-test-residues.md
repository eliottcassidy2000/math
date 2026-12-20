# Exact fixed-width residue exponents from Erdős #935 triple tests

The [width-seven certificate](https://github.com/eliottcassidy2000/math/blob/2a7d7f8355b0afbe3345c9e7bc94bd97719137/research/heraclitus-erdos935-seven-site-simple-prime-transfer.md) left two surplus sites bundled together. An eight-site certificate separates them and gives the exact optimum of the three-term AP inequalities at every fixed width and every residue class of the starting site.

## Statement and source

Write P(m) for the product of primes dividing m exactly once. Let χ=5/3−sqrt(5/2), η=(sqrt(10)−3)/6, and set δ(0)=χ, δ(1)=δ(2)=η. Both constants come from [Theorem 1.2 of the announced OpenAI manuscript, pinned source lines 246–277](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L246-L277). The deduction here does not independently verify its height proof.

For W=product of n through n+k−1 and fixed k≥6, write k=3t+r with 0≤r≤2. The result under those manuscript inputs is

    P(W) ≫_k n^E,    E = tχ + (1/3) sum_{j=0}^{r−1} δ((n+j) mod 3).

Equivalently the retained powerful fraction Q₂(W)/W is O_k(n^(−E)). A leftover site with absolute residue zero pays χ/3, and each other leftover pays η/3. At widths 1,2 the AP-test exponent is 0; at widths 3,4,5 it is χ (by width 3 here we mean three sites, not the site's offset convention).

The input inequalities, on normalized log P, are: a consecutive triple pays χ, and an arbitrary fixed-step triple pays η. Indeed multiplying the three entries by the square of the union of their singleton prime factors makes them powerful; apply the gap bound and use the product of the original singleton reads as an upper bound on this union product. A step-d triple whose first site is a multiple of d pays χ: divide all three sites by d and lose only a bounded term in log P, supported on primes dividing d. All stated costs neglect O_k(1) in the original logs, uniformly in n. Replacing the sum of singleton logs by log P(W) likewise costs O_k(1) since primes ≥k can divide at most one site, and each smaller prime's contribution to the singleton logs is bounded by k log p.

## Eight-site packing

Number the sites 0,…,7. Put weight 2/3 on (0,1,2) and (5,6,7), weight 1/3 on (2,3,4) and (3,4,5), and weight 1/3 on each of (0,3,6) and (1,4,7). Every site has total weight exactly one. The consecutive weights sum to 2, and the last two triples give the two separately priced surplus terms. For a seven-site block, the previous packing uses the single stride-three triple at 0 and consecutive weights totaling 2. For r=1 or 2 and k≥6, start with seven or eight sites respectively and tile the rest by disjoint consecutive triples. At k=6 use two disjoint triples. The bound then follows for every k≥6.

## Sharpness as an inequality system

Assign every site of absolute residue c its own common score a_c. Choose a_c=δ(c)/3 on the r surplus residue classes and a_c≥δ(c)/3 elsewhere, with sum a_0+a_1+a_2=χ; this is possible because η≤χ and at least one class is not surplus. Every step not divisible by three visits each residue once and receives χ. Every step divisible by three stays in one residue and receives 3a_c≥δ(c). If such a step divides its first site its residue is zero, so even the stronger χ requirement is met. Thus this vector satisfies every available three-term AP inequality, regardless of which divisibility marks are present. Its objective is exactly E. In widths 3–5 all contained three-term APs share a site, and putting χ on it and zero elsewhere suffices. This proves optimality of the AP test bank, not attainability by integers and not Erdős #935(i) or #367.

The column-weight sums above can be checked by clearing denominators: the eight-site row weights are 2,2,1,1,1,1, with each site's incident sum 3. In particular the two surplus contributions do not require treating prime divisibility on the two stride-three supports as independent.