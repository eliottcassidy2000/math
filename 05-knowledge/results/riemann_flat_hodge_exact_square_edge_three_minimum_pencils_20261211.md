# The composite square edge has exactly three minimum pencils

The [flat-Hodge Newton-width theorem](https://github.com/eliottcassidy2000/math/commit/dc31899c5609b35d95d2b2797041dad5e691fe93) identifies the gonality for voltages ±1,±s with the first ℓ¹ minimum of y≡s x mod n. Below the Minkowski edge there can be at most two short pencil directions; at equality the geometry changes. On **every sheet count n=2m², m≥2**, the maximum gonality √(2n)=2m is attained, and its slopes are exactly

    s ≡ ±1 + 2m j  (mod 2m²),       j∈(Z/m)^×.

There are 2φ(m) labelled slopes, and **every one has exactly three** distinct minimum pencils, using the Newton-width correspondence between width directions and pencils. The atom has relative mass 1/m for even m and 2/m for odd m among all unit slopes at this sheet count.

## The square-tiling equality argument

Rotate by the integral coordinate change (U,V)=(x+y,x−y). The transformed lattice has determinant 2n=T², where T=2m, and lies in U≡V mod 2. The ℓ¹ norm becomes max(|U|,|V|). If its first minimum is T, lattice translates of an axis-aligned T-square have disjoint interiors, and their density is one by the determinant. They therefore tile the plane: a nonempty open gap would have positive missing area in the period torus.

Such a lattice contains (T,0) or (0,T). To see it, start with a tile [0,T]² and examine the neighboring tiles immediately to its right. A tile covering the interior of that side from the right must have its left coordinate exactly T, since otherwise it overlaps the original tile or misses that side. If one is aligned with the full side, the difference of centers is (T,0). Otherwise two consecutive right neighbors meet along the side, and their vertical offsets differ by T, producing (0,T). This is the two-dimensional square-tiling argument, not simply the Minkowski determinant inequality.

After possibly exchanging U and V, the lattice therefore has basis (T,0),(a,T), with 0≤a<T. The horizontal vector is primitive in the lattice because the minimum is T, and the determinant forces the other vertical coordinate to be T. Checkerboard parity gives a=2k, 0≤k<m. In original coordinates the basis is (m,m),(m+k,k−m). The congruence for (m,m) forces s=1+2mj modulo 2m²; the other vector imposes jk≡−1 mod m. Thus k and j are both units. Conversely every such j gives that basis by taking k=−j^(−1) mod m, and every nonzero vector of the transformed basis has sup-norm ≥T. Exchanging U,V changes y to −y and supplies the other sign. The two orientations are disjoint when m≥2, since s cannot be both 1 and −1 mod 2m.

## Three shortest lines, not two

For 0<k<m, one minimum line is horizontal, represented by (T,0). A vector with V=T and |U|≤T has exactly two possibilities, (2k,T) and (2k−T,T), both strictly inside the horizontal bounds. V=−T gives their negatives; all other nonzero vertical coordinates are too large. Thus there are exactly three unoriented minimum lines, with the two nonhorizontal representatives differing by the horizontal vector. The lattice basis and independent representatives show why the usual two-line cutoff fails right at the square tiling. The case m=1 is separate: the unique unit slope at n=2 gives the unsheared square and has four minimum directions.

Finally φ(2m²)=2mφ(m) if m is even and mφ(m) if m is odd, which gives the relative mass. Direct enumeration at all 39 widths n=2m² with 2≤m≤40 recovered both the exact labelled slope sets and exactly three shortest lines per maximizer.
