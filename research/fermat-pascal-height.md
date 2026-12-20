# Recovering the height pairing after n further squarings

**PROVED.** Let \(k=2^n,\ P=2^k+1,\ n\ge3\), and \(H=\langle2\rangle\)
on the nonzero residues, including nonunits. Fix any unit \(t\).
Use the displacement by
\[
                         b=t^{2^{l+1}},\qquad 0\le l\le n .
\]
For \(l\ge1\) the [ordinary linear height sum](fermat-height-pairing.md#the-measured-entries)
is zero on this displacement at **every** row. A product of spatial
Pascal moments recovers the entire column \(B(\cdot,t)\) from this
same displacement. It needs one nonlinear output coefficient at
degree \(2^l\). All prime multiplicities are allowed.

This is a spatial extension of the
[Pascal moment construction](fermat-carry-moment-ranks.md).
It gives a direct decoder through \(l=n\).
The [exact obstruction to recovering the anchored column](fermat-carry-observation-depth.md)
can occur later, depending on the modulus.

## The lift and its product

Let \(D=2^l\) and work in \(\mathbb F_2[T]/(T^{D+1})\). For
\(1\le x<P\) write \(x-1=\sum_{i=0}^{k-1}x_i2^i\). Put
\[
   A_x=1+T\sum_{i=0}^{k-1}x_i(1+T)^i,\qquad
   R_b(x)=A_{bx}/A_x .
\]
The index on the left of the fraction uses the positive representative.
The degree-one coefficient of \(A_x\) is
\(h(x)=\operatorname{popcount}(x-1)\bmod2\).
Coefficient \(j+1\) XORs precisely the sites whose binary index
contains the bit mask \(j\), by expanding
\((1+T)^i=\prod_{a:\ i_a=1}(1+T^{2^a})\).

Doubling shifts the bits left, replacing the bottom bit by the
complement of the old top bit. Since \((1+T)^k=1+T^k\),
\[
                     A_{2x}=(1+T)A_x .
\]
The extra \(T^{k+1}\) vanishes even at the largest cutoff.
Consequently \(R_b\) is unchanged under doubling and
\(R_{bc}(x)=R_b(cx)R_c(x)\). Its first coefficient is the
ordinary carry \(h(bx)+h(x)\).

For any set \(S\) of nonzero doubling orbits stable under \(t^2\), let
\[
                  \mathcal R_S(c)=\prod_{x\in S}R_c(x),
\]
taking one representative per orbit. Then
\[
 \boxed{\quad
       \mathcal R_S(t^{2^{l+1}})
        = 1+T^{2^l}\sum_{x\in S}\big(h(t^2x)+h(x)\big).
        \quad}                                                   \tag{1}
\]
Indeed the product is multiplicative on the stabilizer of \(S\) by
permutation of its factors. Take its value at \(t^2\) and raise
to the \(2^l\)-th power. Frobenius sends its first coefficient to
degree \(2^l\) and all higher terms disappear. This also proves
vanishing of all intermediate coefficients.

Apply (1) separately to the supports of each coefficient of
\(w_s=C_s+C_1\) from the [pile construction](fermat-height-pairing.md).
Each support is stable under square units. Putting the outputs
back at the corresponding powers of \(Y\) gives \(B(s,t)\), hence
every minor through 3. In particular one can use multiplier
\(3^{2k}\) for the anchor. No roots of that multiplier are needed
in the calculation. The product is over the full support, which
can be extremely large.

## Second degree in ordinary bits

For \(l=1\) let \(m(x)\) be the parity of the bits at odd positions
of \(x-1\), and write \(d_x=h(t^4x)+h(x)\). Extracting degree two
gives the explicit rule
\[
 \sum_{x\in S}D_{t^2}(x)=
 \sum_{x\in S}\big(m(t^4x)+m(x)+h(x)d_x\big)
                  +\binom{\#\{x\in S:d_x=1\}}2\pmod2 .           \tag{2}
\]
Here \(D_c(x)=h(cx)+h(x)\). Each expression inside the first sum
is a well-defined orbit read because it is the degree-two
coefficient of \(R_{t^4}\). The last term is the second binary
digit of the count. This formula uses the actual bit positions
and works whether or not \(J=1+2^{k/2}\) is square.
The [centered-product formula](fermat-centered-carry-products.md)
uses different observations and needs only the flipping rule for
the height.

## Why the precision matters

At \(l=n\), changing \(t\) to \(Jt\) negates \(b\), since
\(J^{2k}=-1\). The two ratios differ by exactly the factor
\(1+T^k\) because \(-1=2^k\). Every lower spatial coefficient
therefore agrees at every site. If \(J\) is nonsquare, the two
columns of the anchored table differ. In fact the Jacobi bit
of \(J\) is zero, while that of 3 is one, so its local sign
vector lies outside the line of 3. This is a real ambiguity
already at \(F_5\).

The same cutoff is sharp as a product identity in the formal
variables. In a smaller truncation the Frobenius power in (1)
is always one. That observation alone would leave open a different
decoder applied **before** aggregation. The example \(t,Jt\)
rules out even such a decoder at these moduli when its only data
about \(t\) are the lower coefficients of the ratios.

**Scope.** The product proves recovery of the original height
pairing. It does not increase its rank. The exponentially later
displacement in the [three-block law](fermat-carry-high-moments.md)
is addressed by the [observation-depth theorem](fermat-carry-observation-depth.md).

## Computation

Run the [exact checker](../04-computation/experiments/fermat_pascal_height.py).

    python3 -B 04-computation/experiments/fermat_pascal_height.py
    python3 -OB 04-computation/experiments/fermat_pascal_height.py

**FINITE-EXACT.** At \(F_2,F_3,F_4\) the program tests doubling
at every nonzero site, finds the full stabilizer by trying every
unit, and checks (1) at every depth on both square classes with
the fixed label list in the source. It also tests (2) directly.
At \(F_5\) it enumerates all \(128^2\) units of 2-power order.
At degrees \(1,2,4,8,16,32\), the first observations admitting a
nonzero column in the zero fiber occur at \(l=1,2,3,4,5,6\)
respectively. For each cutoff the program tests enough sites to
leave only the explicit invisible rotations. The doubling identity
guarantees that these rotations agree at every remaining site.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
prime control, labels, stabilizer 2 13 4
prime control, labels, stabilizer 3 23 8
prime control, labels, stabilizer 4 23 16
F5 spatial degree, last test site, first loss 1 17 1
F5 spatial degree, last test site, first loss 2 15 2
F5 spatial degree, last test site, first loss 4 5 3
F5 spatial degree, last test site, first loss 8 3 4
F5 spatial degree, last test site, first loss 16 3 5
F5 spatial degree, last test site, first loss 32 1 6

cb03f723171ce6112078d9bcdc326a05ff524b7ddaf350976af89c6cda1e3d77 fermat_pascal_height.py
e26a3c851a2f0ba9736bd48beb81189668f9ac1ac47a80dd430266465803f4f4 stdout
```

</details>
