# Shared gap relabeling and reversal

This is a separate quotient of the binary square, not the archived N-vertex metagraph quotient. A single permutation of the m=N−1 gaps acts on both rows and columns. One can further identify transposes. The unit of comparison here is a gap-labeled digraph, not a pair of independently unlabeled tournaments.

For cycle lengths l_i, the permutation fixes 2^c binary squares, where c counts orbits on ordered off-diagonal cells:
\[
 c=\sum_i(l_i-1)+2\sum_{i<j}\gcd(l_i,l_j).
\]
Inside a permutation cycle the nonzero cyclic offset is fixed. Between two cycles each directed rectangle has gcd(l_i,l_j) orbits.

If composition with transpose is allowed, replace each between-cycle term for lengths a,b by gcd(a,b)·gcd(2,lcm(a,b)), since the map alternates the two rectangles and its square advances both entries twice. Inside one cycle of length l, the offsets d and −d are paired. The contribution is (l−1)/2 for l odd. For l even it is l−2+gcd(l,l/2+1): the antipodal offset is fixed as an offset and the starting point advances by l/2+1. Write the resulting total as c^tau. Then Burnside averages 2^c over S_m, or (2^c+2^c^tau)/2 over S_m if transpose is identified.

| N | m | shared relabeling | shared relabeling and transpose |
|---:|---:|---:|---:|
|3|2|3|3|
|4|3|16|13|
|5|4|218|144|
|6|5|9608|5158|
|7|6|1540944|778084|

At N=4 even the latter quotient still has 13 objects, compared with the six unordered pairs with repetition of three converse-merged endpoint nodes. That difference is precisely why independent endpoint classes cannot specify a matrix edge. Replay counts cell orbits directly for every permutation through m=6.
