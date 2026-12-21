# Uniform near-matches for rotated Mondrian grids and FCC/BCC

The equal-area triangle and hexagon period lattices share no nonzero period, and [Pell pairs attain the sharp homogeneous gap along aligned axes](https://github.com/eliottcassidy2000/math/blob/af049ccca89f26131cccc6696452c932db1ff18e/research/weil-mondrian-period-norm-classification-pell-tree.md). A different question is whether two patches can approximate **any prescribed relative offset**, even after an arbitrary rotation. The answer is yes at scale 1/R for triangle–hexagon, with one constant for every rotation. The same argument applies, with weaker exponents, to the square comparison and to the [equal-volume FCC/BCC solid pair](https://github.com/eliottcassidy2000/math/blob/dc108d241b2c3380d0d0f14bbebe7895d58722ec/research/gauss-mondrian-fcc-bcc-eight-lattice-translations.md).

## Exact bounds, with no alignment hypothesis

Normalize tile area or primitive solid-cell volume to one. For each row below, every target offset t and every R>=1 admit period vectors u,v from the two respective lattices such that

    |u−v−t| <= C R^(−α),     |(u+v)/2| <= C R.

| Period lattices | α | C |
|---|---:|---:|
| triangular tiling and hexagonal centers | 1 | 2·3^(1/4) |
| square and either sixty-degree lattice | 1/3 | 2·6^(1/4) |
| FCC and BCC | 1/5 | 6 |

For bounded t, both period lengths are O(R). The exponent 1 in the first row is sharp for a worst-case offset in any fixed disk around zero. The other two rows are upper bounds only. These are differences of marked period vectors, not translations of a polygonal dissection or of a curved solid surface.

## Proof by the two dual norm registers

Let the two period lattices be Lambda and Gamma in R^d. Form the auxiliary lattice in dimension 2d of pairs

    (s(u−v), (u+v)/(2R)),   u in Lambda, v in Gamma,

whose dual consists of

    (ξ,η)=((a−b)/(2s), R(a+b)),   a in Lambda*, b in Gamma*.

This follows by comparing the coefficients of u and v in the dot product. Write X=|a|², Y=|b|², z=|ξ| and w=|η|. For R,s>=1,

    |X−Y| <= (2s/R) zw,
    X+Y = 2s² z² + w²/(2R²) <= 2s²(z²+w²).

Suppose all nonzero dual pairs obey |X^p−Y^p|>=c. Since the geometric sum in the difference of pth powers is bounded by (X+Y)^(p−1), the inequalities and 2zw<=z²+w² give

    c <= (2^(p−1) s^(2p−1)/R) (z²+w²)^p.

Set s=R^(1/(2p−1)). The shortest nonzero dual vector has length at least (c/2^(p−1))^(1/(2p)). The [Euclidean covering-radius transference bound, Banaszczyk, Theorem 2.2](https://link.springer.com/article/10.1007/BF01445125) gives covering radius at most d divided by this lower bound, because the auxiliary lattice is 2d-dimensional. Approximate the single point (s t,0) to obtain the two promised inequalities.

## Checking the arithmetic input

* **Triangle and hexagon.** The dual squared lengths are b/√3 and 2c'/√3, where b,c' are Eisenstein norms (zero allowed). They differ by a nonzero integer multiple of 1/√3: every nonzero Eisenstein norm has even valuation at 2. This gives (p,c)=(1,1/√3).
* **Square and a sixty-degree lattice.** The dual squared lengths are an integer and k times an integer divided by √3, for k=1 or 2. Their squares differ by a nonzero multiple of 1/3. This gives (p,c)=(2,1/3).
* **FCC and BCC.** Put D₃={z in Z³: coordinate sum even}. The covolume-one lattices 2^(−1/3)D₃ and 2^(1/3)D₃* are dual to each other; D₃* consists of the integral and all-half-integral triples. Their squared lengths are 2^(−2/3) times an integer and 2^(−4/3) times an integer, respectively. Cubes therefore differ by a nonzero multiple of 1/16. They cannot be equal at a positive value because that would equate a rational ratio to 2^(2/3). This gives (p,c)=(3,1/16), unchanged on interchanging or rotating the lattices.

For sharpness of the first exponent, cap both primal vectors by M. The earlier norm argument says any nonzero difference has length at least 1/(√3 M), including after arbitrary relative rotation. Pick an offset at radius 1/(2√3 M) from zero; every difference, including zero, is at least that far from the target. This matches the order in the uniform upper bound. Unlike the aligned Pell construction, the covering proof works simultaneously for every test offset and every orientation. Neither operation changes the angular defect at a Petersen corner.
