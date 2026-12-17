# The 37-clock projective system has exactly its multiplicative–Frobenius symmetries

Use the [sharp period-37 register](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset-quotient.md) and [projection census and trace orbit](https://github.com/eliottcassidy2000/math/blob/88f58d7b36bcab9b7bd8b1ae9cc949b3cc5fcba6/research/gilbreath-prime-37-projection-orbits-and-trace.md). Write s=512, q=s², J=F_s, K=F_q, F=F_(q²). The fold subgroup H has order 37(q−1)/3 and contains J*. View S=H/J* as 6,327 projective points in PG(3,J).

**Theorem.** The full projective semilinear stabilizer of S is
```
(H/J*) ⋊ Gal(F/F₂) = C_6327 ⋊ C_36,
```
of order **227,772**, acting by [x]↦[v x^(2^j)] with v∈H. The J-linear stabilizer has order 25,308 and Galois part C₄. This is a statement about the auxiliary projective system, not about all optimizers among binary kernels.

## 1. Recover the 37 occupied K-lines intrinsically

Each occupied K-line contains 171 marked J-points; unoccupied lines contain none. A J-hyperplane has the form Tr_(F/J)(βx)=0. It contains the K-line W defined by Tr_(F/K)(βx)=0. Away from W it meets each K-line in a single J-point.

If W is not occupied, the hyperplane has at most 37 marked points. If W is occupied, rotate it to K by multiplying with a power of ζ. For each of the other 36 directions, Tr_(F/K)(ζ^i)=ζ^(−i)(1+ζ^(2i)) belongs to C=H∩K*. Indeed 2 generates the units modulo 37, so the second factor is conjugate to 1+ζ. The 36 projected occupied cosets are therefore a single cubic class. The hyperplane has either 171 or **207** marked points, and there are 171 hyperplanes of size 207 for each occupied W: select any one of the 171 J-lines in the common projected cubic class as the kernel on the quotient K.

Two distinct 207-point hyperplanes with the same W intersect in that W, with 171 marked points. Two with different W intersect in at most 37 marked points, allowing at most one on each of the 37 occupied lines. The largest hyperplanes and their pair-intersection threshold 37 reconstruct the 37 lines, with no named field coordinate. In particular the [6,327,4] trace evaluation code over J has minimum distance 6,120, and exactly 6,327 projective words of that minimum weight (each gives s−1 scalar multiples).

## 2. A J-linear symmetry of the lines is already K-semilinear

Any J-linear map T:F→F has a unique expression
```
T(x) = a x + b x^s + c x^q + d x^(qs) = A(x)+B(x).
```
Uniqueness follows from the root bound for polynomials of degree at most s³<|F|, and the parameter count gives existence. A is K-linear and B is K-semilinear with automorphism t↦t^s. If T maps the K-line through x to a K-line, A(x),B(x) must be dependent over K: choose t∈K with t^s≠t, and solve for the two vectors from T(x),T(tx). Dependence is equivalent to A(x)B(x)^q+A(x)^qB(x)=0.

Apply this to x=ζ^i at all 37 lines. Since q≡−1 and s≡−6 mod 37, the four Fourier frequencies ±1±s are distinct. Expanding the dependence identity and using the fact that a degree ≤36 polynomial vanishing at all ζ^i is zero shows that every cross determinant vanishes between the two columns
```
(a,c^q), (c,a^q)
```
and the two columns
```
(b,d^q), (d,b^q).
```
If both pairs are nonzero, they must span the same one-dimensional F-line. Then (T(x),T(x)^q) always lies there. This contradicts invertibility, since {(y,y^q): y∈F} spans F² over F. Thus A=0 or B=0. An arbitrary projective semilinear symmetry can first be composed with a field Frobenius (which preserves H) to reduce to the J-linear case.

## 3. No extra Möbius permutations

The coordinate u=x^(q−1) identifies the K-projective line with the norm-one group, and the 37 occupied lines with its μ_37 subgroup. After undoing x↦x^s if necessary, a K-linear map on F induces a fractional linear transformation (Au+B)/(Cu+D). For a transformation preserving μ_37, the polynomial
```
(Au+B)^37 − (Cu+D)^37
```
vanishes on μ_37. Its interior coefficients vanish. If all four entries are nonzero, use the coefficients of u, u⁴, and u⁵, which are present because 37=32+4+1. Dividing those equalities shows that AD/(BC) has both third and fourth power 1. This contradicts invertibility. If one entry vanishes, the u and u^36 coefficients force a diagonal or antidiagonal matrix. Thus u is sent to u times a 37th root of unity, or its reciprocal times such a root. In the original coordinate, this means x↦v x or x↦v x^q, since the projective action on the K-line is faithful modulo K*. Restoring the Frobenius factors leaves exactly x↦v x^(2^j); preservation of S is equivalent to v∈H by testing [1]. The stated groups follow, with Frob acting on the cyclic subgroup by squaring.

The reusable links are [the marked K4 comparison graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) for reconstructing hidden incidence from comparison fibers, [Golay's marked affine support classification](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) for recovering the carrier from occupied cells rather than its raw size, and [finite cyclotomic clock/cokernel separation](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) for distinguishing the subgroup from an arbitrary permutation of its elements. Here trace incidence, four Fourier coefficients, and the binary digits of 37 turn these into one exact rigidity argument.
