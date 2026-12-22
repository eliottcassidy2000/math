# All circular widths with at least three complementary readers: exact two-oblivious-erasure law

Continue the [thin even slack result](https://github.com/eliottcassidy2000/math/blob/9ca34c48234a0d05afa322c1a69cdaf295775242/research/hadamard-circular-two-oblivious-erasures-general-thin-slack-law.md). Compare [Euler's deterministic all-hole-width first rung](https://github.com/eliottcassidy2000/math/blob/9941a8a70b323a924cecadb857cc190ab6284d33/research/euler-circular-hole-width-tight-cover-threshold.md) and [Erdos's triangle repair](https://github.com/eliottcassidy2000/math/blob/eac78479a820cf9371dc10e9276eb5d284ecf370/research/erdos-two-deletion-triangular-erasure-band-odd-fixed-deck.md).

Let n cyclic registers, one width-w window per starting position, 2w-n>=2 and w<n. At most two announced oblivious erased names, private random coins, no reread, zero error. Define a=n-w and t=2w-n=w-a, so complements comprise the t+1 consecutive starts [a,w].

**Exact theorem:**
    
    V(n,w) =
       2+(4 + max(4/(w-1),1/t))/n,  if 3w<2n;
       2(n+1)/(n-1),                 if 3w>=2n.

This includes both parities of n; widths with only one or two complements are not claimed. The wide-slack boundary is a real discontinuity in the correction law, not the continuous extrapolation of thin slack.

## Thin sector, arbitrary parity

First-good query order and first-bad pair have the same normalized distance contributions g,b as in the prior proof: expected attempts for fault distance r equal 2+(4+g_r+b_r)/n; only antipodal distance (when n even) doubles the contributions of labels from the root. The Bayes reduction to two successful windows applies because t+1>=3. Here a>t. Two complementary starts are at mutual distance <=t; their distances to root are >=a. A pair (j,k) of mutually complementary nonzero starts cannot both be distant; if one is distant, the other has distance <=t. For opposite-sign representatives, the sum of distances must lie between a and w; same-sign representatives must differ by at least a, making the small distance <=floor(n/2)-a<=t.

The two lower distance laws are as before, replacing 2s by t:
- 1..t weighted 2/(w-1), t+1..a-1 weighted 1/(w-1), distant zero; g and b each have expected correction at least 2/(w-1).
- Uniform 1..t; g contributes exactly 1/t and b nonnegative.

Take first-good x=a, y=a+d, uniform d in 1..t. Thus g is +1/t on near distances and -1 at a. For L=4/(w-1)>=1/t, take first-bad pairs j=r,k=n-b with (r,b)=(r,a) at weight L-1/t for 1<=r<=t; and (r,w-r) at weight L/2 for t+1<=r<=a-1. The two sets of weights sum to one and the far contribution is tL-1<=1; near and middle corrections are exactly L. When L<=1/t choose (r,w-r) uniformly over t+1<=r<=2t. These r and w-r sets are disjoint, both middle, so max correction exactly 1/t. Thus the construction and bounds do not depend on parity. At 3w<2n the second kink reads w-1=4t, equivalently 7w=4n-1.

## Wide sector: the complement arc has its own complementary pair

Now a<=t, equivalently 3a<=n. Take first-good x=a,y=2a. Both are complementary to 0, and their mutual distance is a. Their correction g is exactly zero (a<n/2).

The uniform two-fault lower bound is the mean position of the second success when revealing fresh names, namely 2(n+1)/(n-1). We attain it for each fixed fault pair using a fractional perfect matching in the complement graph on all nonzero names. Every vertex must have total incident edge weight 1 before normalization. Given such a matching, use its edge as first-bad pair with probability 2 times the edge weight divided by n-1. Each nonzero position then has probability 2/(n-1) of being one of the two endpoints. Folding positions to distances produces correction b_r=4/(n-1) for every r, including the antipode whose single position receives doubled weight. Combining with g=0 attains the uniform bound pointwise.

The fractional perfect matching is explicit:
- Odd n=2m+1: pair j with j+m, j=1,...,m. All distances m are legal.
- Even n=2m: initially pair antipodes (j,j+m) for j=1,...,m-1; leftover m. Replace the pairs touching m-a and m+a by the triangle {m,m-a,m+a} with edge weights 1/2. Their two other antipodes, if distinct from these triangle vertices, are a and n-a, connected with edge weight 1. The triangle and that edge are legal because min(2a,n-2a)>=a (3a<=n). If a=m/2, the two selected triangle vertices were already antipodes; no extra edge is needed. All untouched antipodal pairs retain weight 1.

This is exactly the odd-site repair by one triangular fractional matching, not a limiting approximation. Zero or one fault cannot exceed the two-fault worst cost as in the thin law.

## Replay

80,850 exact folded distance cases across every feasible n<=100, all widths with t>=2. Independent literal simulation of 629,614 rotated policies and fixed-fault cases for n<=28 checked the actual names, no reread, two successful complementary windows, and the predicted integer-weight expectation. This covers the wide sector and the previously omitted odd thin sector. The even wide triangle is tested both with and without the extra antipodal bridge.

## Three archive mechanisms and one peer connection

- [Near-antipodal domino kernel by matching parity](https://github.com/eliottcassidy2000/math/commit/424b4ab76ef0e1c930a9bad2b5ed04d02580faa0): the entire wide-sector construction starts with an antipodal domino matching.
- [Four-to-five carrier threshold for triangle flags by weighted matching](https://github.com/eliottcassidy2000/math/commit/64344edbfa6ed4e652868875163a999f8ef02b6b): the failed even deck is repaired by precisely one half-weight triangle, with a possible extra chord, not another full antipodal pair.
- [Odd heavy cycles matched to private ordinary paths](https://github.com/eliottcassidy2000/math/commit/a47330e4753a835f7bb35a0705878bbae9d0ef6a): the one leftover site is integrated through the two named equal-distance neighbors instead of charging another global query.

Erdos's deletion graph uses a literal triangle to bridge an odd order fixed bank; here the same triangle repair makes a fractional matching on the odd nonzero shore exactly uniform. Euler's deterministic hole-width spacing gives the all-success carrier; the expectation theorem prices differing failure distances. Independent tuple observation, not a prime distribution result.
