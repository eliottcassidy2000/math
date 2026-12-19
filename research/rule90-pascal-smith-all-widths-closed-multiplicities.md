# Closed all-width Smith multiplicities for binary Pascal and Rule 90

The [integral staircase](https://github.com/eliottcassidy2000/math/blob/76c817d17036beee5c064c1c1226713dc863d0e6/research/hadamard-rule90-pascal-full-count-lattice-smith-staircase.md) yields a closed formula for every exponent, not just the largest one. At Pascal width n≥2 put x=n−1. For j≥1 put T=2^(j−1) and define
```
F_j(x)=0                                   if x≤T;
F_j(x)=2^L−1+min(2^L,x−T·2^L)             otherwise,
L=floor(log₂((x−1)/T)).
```
Then the number of copies of invariant 1 is **x+1**, and for j≥1 the multiplicity of 2^j is
```
m_j = F_j − 2F_(j+1) + F_(j+2).
```
The exact index in the saturated integer count lattice is **2^(x−1)=2^(n−2)**. For the physical Rule 90 window replace n by ceil(width/2); the width-one physical list is separately primitive.

## Proof

In coordinate x=n−1 the two parents have sizes floor(x/2) and ceil(x/2). The recursion forms the balanced binary splitting tree with x unit leaves. Every leaf contributes two primitive directions. At an internal node of size y, one entry at exponent ceil(log₂ y)−1 is moved up to exponent ceil(log₂ y). This follows from the largest invariant of the ceil-half parent, which is the designated one that doubles.

At depth d the sizes differ by at most one, distributed as floor(x/2^d) and ceil(x/2^d). The number of nodes at that depth whose size exceeds T is clamp(x−T·2^d,0,2^d). One may pad the tree below terminal unit leaves with zeros and ones to make this formula apply at every depth; it never counts padded nodes. For x>T all levels d<L contribute 2^d, level L contributes min(2^L,x−T·2^L), and later levels contribute zero. Thus F_j counts nodes whose doubling lands at exponent ≥j. An exact landing at exponent j contributes one copy, while a landing at exponent j+1 removes one copy at exponent j. Differencing gives the formula. All x−1 internal nodes increase the sum of exponents by exactly one, giving the index.

For x=2^a, the formula simplifies to m_0=x+1, m_j=x/2^(j+1) for 1≤j<a and m_a=1. Along the physical widths 2^k, use x=2^(k−1)−1; the index is 2^(2^(k−1)−2). Compare [the Rule 150 dyadic Smith index](https://github.com/eliottcassidy2000/math/blob/e58738771a2c575a5dbdaf505ff56f0e9543cf31/research/rule150-dyadic-smith-multiplicities-and-index.md), whose base-two logarithm grows as 7/4 times physical width rather than 1/2. This comparison measures lattice index, not a nonlinear Rule 30 statistic.