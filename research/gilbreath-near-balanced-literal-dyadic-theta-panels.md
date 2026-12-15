# Literal dyadic theta panels with nearly equal arms

The [N+1-read unrestricted first-panel optimum](https://github.com/eliottcassidy2000/math/blob/015928cabe1cf7fa4efcdea79cd44cea2250d588/research/gilbreath-two-audit-unrestricted-balanced-theta-optimum.md) calls for a theta with balanced paths, then asks whether literal dyadic strides can realize it. Here is a spanning theta on positions 0,...,N−1 for every N=2^m≥64, with every edge a nonwrapping power-of-two difference. Its three path lengths are (q,q,N+1−2q), where q=floor((N+1)/3). This attains the exact unrestricted first-panel suspect-cap optimum for odd m, and is one suspect above it for even m. This is a first-panel construction, *not* a matched parallel decoding upper bound with dyadic repair.

## Port splice

A contiguous interval of even length has the cycle formed by its even offsets in increasing order, then its odd offsets in decreasing order. It uses strides 1 and 2. Take A=N−B with B=q−1, and t=3N/8+1−q. For the given powers of two, A,B,t are even and 4≤t≤B−4. For example at N=64, B=20,t=4; t grows at rate N/24, whereas B−t grows at rate 7N/24. Put one such cycle on [0,A) and two on [A,A+t) and [A+t,N), with integer endpoints.

In the latter two cycles, delete edges (A+t−4,A+t−2) and (A+t,A+t+2). Splice with (A+t−4,A+t) and (A+t−2,A+t+2). Those are literal stride-4 comparisons joining the two cycles into one. Crucially this keeps the adjacent port edge x=A+t−2 to y=A+t−1. Remove xy to get a spanning path in [A,N) with endpoints x,y. Add the two physical jumps (x,u) and (y,v), where u=x−N/2 and v=y−N/4. Both u and v belong to [0,A), u is even and v is odd, and their jumps have exactly the stated dyadic lengths. The graph is precisely three internally disjoint u–v paths.

The arm through [A,N) has length B+1=q. On the first cycle the arc from u up the even row, over the turn at the high end, then down the odd row to v has length
`(A−2−u)/2 + 1 + (A−1−v)/2 = 3N/8+1−t = q.`
The other arc has length A−q=N+1−2q. When m is odd, N+1 is divisible by 3, so all three lengths are q. When m is even, the lengths are q,q,q+2, one above ceil((N+1)/3) in the largest class. At N=128 they are (43,43,43); at 512 they are (171,171,171). Verified literal edges and all arm lengths through N=16384.

## Coding consequence and boundary

In a theta, exactly two edges in one arm form a two-edge cut; any candidate lie in another arm has a different syndrome. Thus each of the three arms is an exact suspect class (compare [the general series-class criterion](https://github.com/eliottcassidy2000/math/blob/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74/research/gilbreath-first-panel-series-class-exact-one-lie-branches.md)). This realizes the first-panel design bound N+1 using only strides {1,2,4,N/4,N/2}. It removes the first geometry obstruction but not the last: parallel repair now needs a bank of *available* dyadic chords that separates cuts along the spliced arms. The unrestricted ceil(t/2) chord bound is not asserted for those arms. Likewise none of this gives a lower bound for actual prime-residue variation.
