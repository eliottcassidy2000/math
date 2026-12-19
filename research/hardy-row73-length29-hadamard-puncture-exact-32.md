# A sharp Hadamard-puncture obstruction at length 29

The remaining [64-word row-73 report-code question](https://github.com/eliottcassidy2000/math/blob/4ea02c1ba0934e529476b33a96d8261a4ab2bfe/research/hardy-row73-nonlinear-64-word-small-distances-literature.md) is whether a binary code of length 29 and distance at least 14 has 64 words. The possible construction cannot come from a length-32, distance-16 bank by deleting three coordinates, even if one is allowed to select a subset: **any three-column puncture of the 64 rows and negatives of a 32×32 Hadamard matrix contains at most 32 mutually distance-14 words**, and the number 32 is attained.

## Four marked bins

Choose one sign for each antipodal row pair so that its first deleted coordinate is +1. Sort the 32 representative rows by their signs on the other two deleted coordinates. This gives four bins of exactly eight rows: each of the two relative-sign columns sums to zero by orthogonality to the first deleted column, and their product also sums to zero by mutual orthogonality. The four joint frequencies are therefore equal.

For words from distinct antipodal row pairs, the original distance is 16 and it drops below 14 exactly when the three deleted signs are all opposite. Within a bin this excludes choosing opposite orientations from different row pairs. One can take one common orientation in all eight pairs, or take both orientations of a single pair and no other words from that bin. The latter gives only two. Between different bins the deleted words cannot be opposite, so the bound of 8 per bin is attained simultaneously. This is a four-bin physical reading constraint, not a bound on arbitrary nonlinear codes.

## Every perfectly extended candidate would be of this form

Suppose a length-29 size-64 candidate could gain three extra binary coordinates preserving its words and raising its minimum distance to 16. Normalize the signs of that length-32 code to unit vectors and let G be the Gram matrix. Its off-diagonal entries are nonpositive. Their absolute values sum to at most 64 because the sum of all Gram entries is nonnegative. Their squares sum to at most the same 64 because each magnitude is at most one. Thus tr(G²)<=128. Since tr(G)=64 and rank(G)<=32, equality is necessary throughout. In particular every off-diagonal entry is 0 or −1 and the sum is −64; each row can have at most one −1, so each has exactly one. Accordingly the extended code is precisely 32 mutually orthogonal antipodal pairs, a signed Hadamard bank. The puncture bound then contradicts 64. Adding two coordinates to reach length 31 and distance 15 is likewise impossible by a further overall parity bit.

This eliminates the obvious Hadamard extension route and gives an exact bound inside that route. It leaves the unrestricted (29,64,14) decision open and says nothing about faults on the six original physical digits.
