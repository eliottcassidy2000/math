# Rule 90: the joint live-cell measure of a dyadic strip

Extend [Cauchy's Stern count](https://github.com/eliottcassidy2000/math/blob/36c8900edfd71a5cbbdda80f1b527b7558900fd7/research/cauchy-rule90-stern-dyadic-strip-census.md) from its distance marginal to both spatial and temporal coordinates. In a dyadic shell [P,2P), put W=2^k<P and count every live site with |x|≤W. Write the backward time as q=2P−t. At q<W the exact number of live sites is
```
2^(k−popcount(q−1)),
```
and at q=W it is 2. Therefore if a live cell is drawn uniformly, the law of the k digits of q−1 is the independent Bernoulli(1/3) word, with just one extra copy of the all-ones word before renormalization. Its total variation distance from the product law is at most 1/(3^k+1).

## The fixed-time complement

For d=|x|>0, the packet relation is d−1=(q−1)+2s, with s disjoint from q−1 in binary. Each bit place independently chooses the digit 0,1,2 according to whether it is unused, belongs to q−1, or belongs to s. Hence all 3^k digit choices give the unrestricted packet coordinate 0≤d−1≤2W−2. The width restriction keeps d−1≤W−1. Independently at every digit interchange 0 with 2 and keep 1. This preserves q and reflects d−1 about W−1. The only sequence attaining equality is all ones: W−1 has only one hyperbinary expansion, inductively by its lowest odd digit. So at q<W exactly half of the 2^(k−popcount(q−1)) unrestricted choices survive. At q=W the unique all-ones choice survives. Reflecting spatial sign gives the stated counts.

## The two-dimensional limit, not just a frequency exponent

Scale the positive-side coordinates to (ξ,τ)=((d−1)/W,(q−1)/W). In the limit the uniform live-cell measure is the equal-weight self-similar measure with digits (0,0),(1,1),(2,0) in base 2, conditioned to ξ≤1. The law of the first k independent digits gives the unconditioned discretizations. Reflection ξ↦2−ξ preserves τ, and the cutting line has no mass: for each k its exact-distance-one-bin probability is O((2/3)^k), since any d has at most 2^k digit representatives. Thus conditioning passes to the limit and does not change the τ marginal. The τ projection has dimension H₂(1/3), whereas the planar measure has dimension log₂3 by the separated interiors of the three half-size triangles. Conditioning on this positive-mass half preserves exact dimensionality. This connects the actual Rule 90 strip to the [Rule 150 renewal dimension](https://github.com/eliottcassidy2000/math/blob/ace7fc6ed58c33ca6a36b63ff7dcfc0a5200d1df/research/littlewood-rule150-report-renewal-and-dimension.md), without identifying births, stationary time reads, and pooled live cells.

The calculation relies on the exact binary impulse kernel and says nothing about the nonlinear Rule 30 center or the integer Gilbreath wall.
