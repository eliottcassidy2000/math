# Rank, unrank and multiplicity for the all-odd three-gap carry spectrum

This is a counting and indexing consequence of [Hadamard's strict lexicographic theorem](https://github.com/eliottcassidy2000/math/commit/8977d0357ddd736388fb4d7b8859784074582b40), not a comparison with mixed-parity or noncentral sectors.

Let r be even and at least 6. Write the sorted gaps as (2a+1,2d+1,2e+1), with a<=d<=e and a+d+e=n=(r−6)/2. Let the leading (largest) value have rank zero within this sector. At a fixed a, the next coordinate runs from a through floor((n−a)/2). Therefore its rank is

    rank(a,d) = sum_(j=0)^(a−1) [floor((n−j)/2)−j+1] + d−a.

The prefix sum costs constant arithmetic operations: use floor((n−j)/2)=floor(n/2)−floor(j/2)−1[n even and j odd] and sum floor(j/2) over j<a as floor((a−1)^2/4). Hence binary search on a un-ranks any given spectrum entry with O(log r) integer comparisons, then d and e follow uniquely. No carry matrices are needed to locate the requested entry; the cubic is needed only to evaluate its count.

There are floor((n²+6n+12)/12) distinct values within the sector: summing the same row sizes through floor(n/3) and reducing n mod 6 gives the formula. Equivalently use the generating function 1/[(1−x)(1−x²)(1−x³)] by writing the independent differences a,d−a,e−d. The multiplicity of each entry as a count of actual residues is

    4r     if a,d,e are all distinct;
    2r     if exactly two are equal;
    2r/3   if all three are equal.

For three distinct gaps there are two circular orders up to rotation, which reversal exchanges. Each order has r positions because its gap pattern has no rotational stabilizer. Exactly two equal leaves one circular order, still with r positions. All equal leaves one order, with stabilizer of order three. Finally every defect pattern lifts to two complementary central words because the three defects have the required reflected parity. Distinct central words represent distinct residues: subtract the fixed (b−1) word and use ordinary radix-b uniqueness, with values spanning an interval shorter than the modulus. Thus the factors are literal residue counts, not just abstract orbit sizes. Width 6 fits the equal-gap case, giving 4. At width 18 the top entry has gaps (1,1,13) and multiplicity 36, while the equal-gap entry has gaps (5,5,5) and multiplicity 12.

Three archive links: [binary one-hole convolution](https://github.com/eliottcassidy2000/math/commit/3b9f1d558ade85dec5e18fdc13547d74503de0fe) distinguishes equal counts from individual residues; [Collatz position clock](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) distinguishes named marks from clock orbits; [signed-table first-return read](https://github.com/eliottcassidy2000/math/commit/4d15f00c7c8c4655d002ddc364b6aca8e6d4d6ed) supplies the corresponding stabilizer-vs-period viewpoint. This indexing does not imply a distribution theorem for digits of pi.
