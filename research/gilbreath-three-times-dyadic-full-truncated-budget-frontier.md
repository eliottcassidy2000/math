# The entire three-times-dyadic Pascal frontier

Define F(n,C) to be the least unpunctured output support of a polynomial over any field with constant 1 and at most C nonzero coefficients, evaluated on the binary-subset prefix [0,n−1]. For every power of two d and every n≥1,
```
F(n,3d)=1                                  if n≤2d;
F(n,3d)=max(h/(2d), ceil((n−h)/d))         if n≥2d,
```
where h is the largest power of two not exceeding n. The two expressions agree at n=2d. This extends the [three-coefficient case](https://github.com/eliottcassidy2000/math/blob/31cfe3bfabfbb999249a10b4c7c0327adf900c35/research/gilbreath-truncated-pascal-exact-three-coefficient-uncertainty.md) and the [seven-times-dyadic family](https://github.com/eliottcassidy2000/math/blob/895e3f779841343af25488de688b0d735b5ae9d6/research/gilbreath-seven-times-dyadic-exact-three-times-budget.md) to the entire width range, including beyond the initial plateau.

## Upper bound

For n≤2d, the delta at zero is obtained by restricting the full coordinate product, which uses exactly n coefficients in the prefix and has one nonzero output. For n≥2d, take a sharp three-term polynomial on the high bits with width ceil(n/d) and multiply it by the product of (1−x_i) on the low log₂d bits. This selects the physical sites divisible by d and uses at most 3d coefficients. If a high-bit monomial in this product spills beyond the retained prefix after multiplication, drop those inaccessible coefficients: the prefix is a downset, so they cannot contribute. For n=h+t this high-width example has cost max(h/(2d),ceil(t/d)), also when the ceiling has just reached 2h/d.

## Lower bound

Induct on width, with the bound 1 immediate when n≤2d. Write n=h+t with 0≤t<h. Split at the highest bit and let A,B be the term counts in the lower and upper original coefficient slices. Let u,v be the resulting value lists on the two sheets. The lower full cube always pays wt(u)≥h/(2d), by the [marked full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md). This is enough for t≤h/2.

For t>h/2, consider the constant of the polynomial producing v:

* If it is nonzero, that polynomial still uses at most 3d terms. Testing the upper prefix at its own width gives wt(v)≥F(t,3d). When h≥4d, the largest power of two in t is h/2 and induction gives wt(v)≥ceil((t−h/2)/d). Add wt(u) to obtain ceil(t/d). When h=2d, wt(v)≥1 is already enough, as ceil(t/d)=2.
* If the upper constant cancels and A<2d, the lower staircase gives wt(u)≥h/d≥ceil(t/d). Otherwise A≥2d and B≤d. The upper **original** coefficient slice has nonzero constant. Its value support on the upper prefix is at least ceil(t/d) by the product inequality. Those values are the difference of the two observed sheets on the upper addresses, so their support cannot exceed the sum of the observed supports.

This is a recursive split, not an independence assumption. The sharper upper-apex-survives branch uses the **same fixed-budget problem on the shorter prefix**, rather than charging the upper output by its product bound alone. At width 31 and budget 6 the exact result is 8; the one-level product-based bound only gives 7. An explicit binary witness is (1+x₀)(1+x₃+x₄).

The archive mechanism is a tensor of low-bit marks with a high-bit nonproduct seed, followed by reusing the actual truncated address in the recursive bound. It uses neither an integer absolute-difference lifting nor an actual-prime assumption.
