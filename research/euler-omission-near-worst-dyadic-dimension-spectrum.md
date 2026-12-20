# Exact dyadic moment spectrum for the near-worst recoding deficit

The [carry law for p=2,k=3](https://github.com/eliottcassidy2000/math/blob/dce959ad690344cd8fa38aa98f4debb3cbc550d8/research/erdos-omission-near-worst-digit-budget-carry-law.md) identifies the normalized cost deficit Y with binary digits that flip with probability 1/4, starting at digit zero. Its singular distribution has full support. The following formulas describe how its mass concentrates, not just its small-deficit tail.

For any real q and level h, over the half-open dyadic intervals I of length 2^(-h),
```
Σ_I P(Y∈I)^q = [(3/4)^q+(1/4)^q]^h.
```
A prefix of length h with j flips has mass (3/4)^(h−j)(1/4)^j. The flip sequence is a bijective change of coordinates from the binary prefix, so exactly binom(h,j) intervals carry that mass. This proves the whole finite spectrum (and includes q<0 since every interval has positive mass). The Rényi dimension for q≠1 is log_2((3/4)^q+(1/4)^q)/(1−q).

The probability measure is exact dimensional, with dimension H_2(1/4), the binary entropy. Indeed the strong law gives the dyadic pointwise dimension. To pass to ordinary intervals, almost surely the longest constant-digit run in the first h bits is O(log h): the probability of a run of length m at some location is at most h(3/4)^(m−1), and a sufficiently large multiple of log h makes that bound summable. The two neighboring dyadic words at depth h then differ in only O(log h) terminal digits (binary increment or decrement), so their masses differ from the containing word by at most a polynomial factor. A ball of radius 2^(-h) contains that word's interval and meets at most its two neighbors, up to null endpoints. Thus the ordinary pointwise dimension agrees almost surely.

The distribution function has sharp global Hölder exponent log_2(4/3), strictly smaller than the typical dimension H_2(1/4). Every interval of length at most 2^(-h) meets at most two level-h cells, each of mass at most (3/4)^h. This gives the Hölder bound, while the leftmost cells attain that upper mass at every h and preclude a larger exponent. The small-deficit exponent is therefore the worst local exponent of the full law, not the dimension seen from a typical near-worst vector. This concerns the synthetic reference digit model.
