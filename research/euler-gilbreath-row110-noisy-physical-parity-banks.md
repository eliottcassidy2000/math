# Robust raw parity readback from the row-110 seed: 128 or 224 reads

The [punctured Pascal read-bank theorem](https://github.com/eliottcassidy2000/math/blob/a5e95f2c78f58e69d7fd11e4fe6fa03fdf6c63a8/research/gauss-gilbreath-seed-parity-punctured-pascal-read-bases.md) needs 110 error-free physical reads when the full seed parity is supplied. Allow distinct physical sites in a residue lane to be queried separately, but do not reread any physical site. The minimum **fixed** bank grows to **128** to tolerate one erased read, or **224** to tolerate one wrong read (equivalently two erased reads). The 262,144-site prefix supplies many distinct physical sites per residue, so repeated residue measurements here never require physical rereads.

## Weighted distance recursion

Raw parity differences for the same seed are the Pascal code C_110 on a 128-period. Let w_x count the physical reads taken in residue x. The induced Hamming weight of a nonzero codeword c is Σ_x w_x c_x. To tolerate s−1 erasures requires minimum weight at least s; one wrong bit requires weight at least 3, by disjoint radius-one Hamming balls.

For P=2h and t>h, write c=(f,f+g) on the two halves, where f is arbitrary at the h lower addresses and g belongs to C_(t−h). If g=0, the minimum nonzero weight is min_x(w_x+w_(x+h)). If g≠0, independently choosing f to place the one in the cheaper half at each support address of g, and zero elsewhere, gives exactly the weight of g under v_x=min(w_x,w_(x+h)). Thus the distance is the smaller of the local pair minimum and the recursively weighted distance of C_(t−h). If t≤h the code repeats, simply replacing each pair of weights by its sum. This is the distance version of the union/intersection rank recursion.

## Sharp counts at t=110

The outer 64 pairs must each have total weight at least s. With s=2, read each of 128 residues once: for g∈C_46 on 64 positions the minimum ordinary weight is 2, so the bound is attained.

For s=3, group the 64 lower addresses in the 32 pairs (x,x+32). The weight-two words of C_46 have exactly these supports. Indeed its dual is C_18, which depends only on the low five address bits and includes the five singleton-bit columns. Orthogonality of two impulses is therefore equivalent to matching those five bits. There are no weight-one words since the constant column is in the dual.

For each pair (x,x+32), the two minima v_x,v_(x+32) must sum to at least 3. At least one minimum is therefore ≥2, so that outer pair has total ≥4 while the other must have total ≥3. This prices each four-lane block at 7 and proves the 224 lower bound. Attain it by reading both lanes twice at one of its two lower addresses and reading one lane twice and the other once at the other lower address. Every weight-two g sees 3; every heavier g has at least three support addresses and v≥1 everywhere. The first local-pair constraint holds too. Hence the minimum distance is exactly 3. These are fixed physical-read costs for the binary projection with the seed supplied, not integer seed formation.
