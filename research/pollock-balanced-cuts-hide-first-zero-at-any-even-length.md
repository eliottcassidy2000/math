# A balanced sign cube can hide its first zero until any prescribed even length

This extends the [three-factor sign-cube sector](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md), not the full residue product with zero axes.

For every r≥2 there is a half-bank in the nonzero sign cube of dimension D=binom(2r,r)/2 with no nonempty zero sum of fewer than 2r slots and exactly one multiset of length 2r that sums to zero. Slots may repeat a label. In particular ten CRT factors suffice for a four-slot-safe half-bank with a genuine six-slot zero. The bank is not an open linear halfspace.

## Construction and proof

Let M have 2r columns, and one row for each complementary pair of r-subsets of [2r]; take the subset containing 1 as representative. The row indexed by S records +1 on S and −1 off S. Let c_i be column i and W the real column span. Every row has sum zero. For any i,j choose one r-subset containing i and not j and swap them; signed representatives of these two rows differ by 2(e_i−e_j). Thus the kernel of M consists exactly of constant vectors.

The only cube vertices in W are ±c_i. In fact, if M a is a cube vertex, compare the same two signed rows: their values are ±1, so a_i−a_j is in {−1,0,1}. The a_i are therefore constant or take two levels a and a+1. Constant gives the zero vector. If k entries are at the high level, the row indexed by any r-subset has value 2t−k where t is its number of high entries. As t ranges from max(0,k−r) to min(k,r), these values have endpoints ±min(k,2r−k). Thus k must be 1 or 2r−1, and the vertex is a column or its negative.

Choose an integral w perpendicular to W and nonorthogonal to every cube vertex not in W. This is possible: each such vertex excludes one proper rational hyperplane in W-perp, and a finite union of proper hyperplanes does not cover a rational vector space. Select the vertices with w·x>0, and on its zero slice select the c_i. This is an antipodal transversal. A zero sum uses only the c_i since all other selected vertices have positive w·x. The multiplicities then lie in the constant kernel of M. The shortest nonempty relation therefore uses each c_i exactly once. A strict linear separator for the entire bank cannot exist because those very columns sum to zero.

## Local arithmetic and the integral seam

Choose D distinct primes exceeding 2r and, at each prime, one fixed nonzero magnitude; the two allowed residues there are that magnitude and its negative. At lengths ≤2r, a zero index sum is equivalent to literal sign balance in every coordinate: the prime cannot divide a nonzero signed count with magnitude ≤2r. Sign balance also implies zero cube sum, since cubing multiplies each sign by the same local cube of the magnitude. CRT gives physical positive indices and permits distinct period copies of each label. This result concerns the selected sign sector, not density in the full CRT residue group or Pollock's conjecture.

The same M gives an exact local-to-integral comparison. With A={z∈Z^(2r): sum z=0}, the row lattice is 2A+Zs for any one row s: row swaps generate 2A, and every signed row agrees with s modulo 2. Consequently A divided by the row lattice is (Z/2)^(2r−2). Equivalently, for an integral y∈W the anchored inverse a_(2r)=0 has denominator at most 2 and satisfies max |a_i|≤max |y_S|, by reading differences of two signed rows. Some y really need 2 (the quotient is nontrivial). The missing bits measure a comparison inside one marked integral chart, not a geometric Frobenius descent or the absolute shtuka.

For r=2 the zero is the parity tetrahedron. At r=3 the same recipe has ten coordinates, one for each 3+3 split of six labels, and exactly six marks participate in the first zero. These columns are intrinsically registered: collapsing the balanced rows to a single aggregate discards the information that the least zero uses every named column.
