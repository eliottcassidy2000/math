# Fixed span and first-moment all-prime Gilbreath aliases at width six

The rows `(2,3,5,11,43,47)` and `(2,3,5,13,41,47)` both start with the first three actual primes. They have the same endpoint 47, the same sum of top entries, identical parity triangles, and identical comparison signs including ties. Their apices are 1 and 3 respectively. They are all-prime rows but skip primes after 5.

The change in top entries is (+2,−2,0) on the three unpinned entries, hence the full forward-gap change there is (+2,−4,+2). Both the total gap and its first index-weighted moment are unchanged. More generally the latter equality follows by summation by parts from the fixed endpoints and equal top sum.

## Uniform family

Choose twin primes x,x+2 with x≥11. Let z>4x−12 be such that z,z+2,z+6 are all prime. Put
```
A = (2,3,5,x,  z+2,z+6)
B = (2,3,5,x+2,z,  z+6).
```
Their initial three prime entries stay fixed. The successive rows in A are
```
(1,2,x−5,z+2−x,4)
(1,x−7,z+7−2x,z−2−x)
(x−8,z+14−3x,x−9)
(z+22−4x,z+23−4x)
(1)
```
and in B they are
```
(1,2,x−3,z−x−2,6)
(1,x−5,z+1−2x,z−8−x)
(x−6,z+6−3x,x−9)
(z+12−4x,z+15−4x)
(3).
```
The bounds on x,z force the order signs in these rows to agree. The even top-entry change forces all parity rows to agree. The first exhibit is x=11,z=41. Infinitely many z would follow from the prime-tuple conjecture for the admissible triple (0,2,6); no infinitude or consecutive-prime assertion is needed for the displayed witness.

## Minimum width for this two-coordinate transfer

For width at most four, pinning at least two initial primes and the final value leaves at most one movable entry, so an equal top sum prevents any change. At width five, the only case with two movable positions is to pin the first two primes, and those two positions have path counts binom(4,2)=6 and binom(4,3)=4. A fixed sign/equality comparison sheet makes each coefficient a signed sum of its paths, preserving the parity of that count. Each movable even top difference therefore contributes a multiple of four to the apex change, not two. Width six is sharp.

A bounded search (initial prefix lengths through 1000, twin starts within 35 prime positions at each of two stages, and up to 49 terminal offsets) produced 128 signed witnesses among 97,440 endpoint tests made after both initial seam signs matched. The theorem is independent of this search.

## Exact terminal offsets when x=11

For each integer z≥41 the only integers d>2 for which appending the common terminal y=z+d gives the same comparison sheet and apices {1,3} are **d=6,10,14**. For prime z,z+2,y, the middle offset is impossible modulo 3, so there are exactly two prime patterns in this sector: (0,2,6) and (0,2,14). At d=6 or 10 the ordered apices are (1,3); at d=14 they are (3,1). Example for the second prime pattern: z=59 and y=73.

To see completeness, the right edges before y are
```
A: (z+2,z−9,z−15,z−19,z−22)
B: (z,  z−13,z−21,z−27,z−32).
```
The initial new first differences are d−2,d. Against the next old edge, the signed differences are d−z+7,d−z+13, so to agree both must be negative (d<z−13) or positive (d>z−7). They cannot both vanish.

In the negative case, the next comparison is 8−d on both rows. Its magnitude u=|d−8| is always strictly below z−19 for z≥41 and d<z−13. Thus matching signs at the following row require both comparisons to be negative. The two final signed values are now 3−u and 5−u. They have matching signs and magnitudes {1,3} only at u=2 or 6. This yields d=6,10,14 (the possibility d=2 is excluded).

In the positive case, the two subsequent comparisons are d−2z+22 and d−2z+34. Matching requires a strict common sign. If both are negative, the following tests are z−d−3,z−d−7, of which the second is strictly negative. The matching branch then gives final signed values d−2z+25,d−2z+39. If both are positive, the two following tests are d−3z+41,d−3z+61. Their common negative or positive signs give final signed-value differences of magnitude 10 or 30 respectively. Thus all matching positive-case branches have final differences of magnitude 10,14,30, none compatible with matching signs and magnitudes {1,3}.

Independent direct reconstruction passed all 363,010 checks for 41≤z≤350 and 3≤d≤6z.
