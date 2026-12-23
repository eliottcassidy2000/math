# Cycle 98/223 — 000031: All finite group multiplication tables, with one cyclic-four exception

Pinned 000031 title inspires a near-linear size constraint; independent pure group and incidence mathematics. We complete the preceding odd group theorem in the even case.

**Theorem.** For every finite group G of order m>=2, the binary span of row, column and product-symbol indicators has rank 3m−2−dim_F2 Hom(G,C2). Minimum positive support is m except C3 (where it is 2). Every minimum output is a single named line except C3 and C4. In C4 precisely 28 supports attain 4: 12 named lines, 12 with sorted family load profiles (0022,1111,1111), and 4 with (0022,0022,0022). V4 has only the 12 lines. This is an intrinsic even/odd and cyclic/noncyclic cutoff in a fixed three-shore geometry.

## Rank
Y(x,y)=a(x)+b(y)+c(xy)=0 iff after shifting two arbitrary constants, all three labels equal one homomorphism f:G→F2. This follows by evaluating at the identity in the row and column, then the multiplication equation. Hence kernel dimension 2+dim Hom, proving rank.

## Even m>=6
Suppose nonzero Y has weight w<=m. To treat empty rows and columns, reindex by x=r x',y=y' s,z=r z' s so chosen empty row and column are at e. Subtract two label constants without changing Y, and the empty row/column identities force Y=f(x)+f(y)+f(xy), f(e)=0. Empty rows define the **affine left stabilizer** H={h:f(hy)=f(y)+f(h) for all y}; empty columns similarly K. Both are subgroups, since a composition adds the two constants and evaluation at e supplies f of the product. If an empty product-symbol fiber t exists, equation f(x)+f(x^(-1)t)=f(t) conjugates H,K by inversion and translation, so both have size h. Y is invariant under y→yk, k in K. Thus every nonempty row costs at least h and w>=h(m−h).

For even m, summing a line removes its own label entirely; each entire family of lines has the SAME output parity. The three family parities add to zero. If w<m, all three families have empty lines. If w=m and at least two families have empty lines, their two zero parities force the third parity zero too, so it cannot have m positive lines (each would cost at least2), and it also has an empty line.

In that all-empty-families case H proper unless Y=0. If h>=2, properness h<=m/2 and h(m−h)>=2(m−2)>m. If h=1 there is exactly one empty row, but each other row has positive even weight, so w>=2(m−1)>m. This excludes all three empty families. In particular w<m is impossible.

At w=m, all three families cannot have no empty line, because then the three parity bits would be 1,1,1, violating their sum zero. There is exactly one family with empty lines; permuting the families of a group table gives another group table up to inversion and row/column relabel, so call it the row family. Choose one empty row at e. By subtracting constants write Y(x,y)=a(x)+f(y)+f(xy). Let H now be the affine left stabilizer of f, namely h∈H if f(hy)=f(y)+chi(h) for a constant independent of y. chi is a homomorphism H→F2. If H=G, all rows are constant and weight m means one full row. If H proper, each row x outside H is nonconstant, nonempty, and since the family parity is zero, has weight at least2. Hence m=w>=2(m−|H|), with |H|<=m/2. Equality forces index2, all outside rows of weight2, all in H empty.

But an index2 subgroup is normal. For x outside H and y=hr in either left coset of H,
```
f(xy)+f(y)=chi(xhx^(-1))+chi(h)+f(xr)+f(r).
```
The difference of the two characters is a homomorphism H→F2. If nonzero it is balanced on each coset, giving row weight m/2; if zero the row is constant on each coset, giving possible weights 0,m/2,m. Adding a(x) only complements these cases. Consequently every nonempty outside row weighs at least m/2>2, contradiction. Thus only one full line is possible. QED.

Odd m>=5 was proved in the preceding note using the odd parity register. At m=2 direct table span has rank3 and six two-cell supports, exactly all named lines. At order3 the previous minimum2 and nine extremizers follow from the order1 Latin subsquare classification. Both groups of order4 can be fully enumerated below, establishing the exceptional case.

## Exact enumeration
For group operation product and each cell (x,y), set bit mx+y in masks x,m+y,2m+product(x,y). Gaussian elimination over F2 on the masks (leading-bit pivot), then Gray-code XOR of basis masks enumerates every output exactly once. Count popcounts; for C4 compute intersections with each of the 12 line masks and sort each four-entry vector. Results:
```
group      rank min #min   #outputs
C2            3   2    6          8
C4            9   4   28        512
V4            8   4   12        256
C6           15   6   18      32768
S3           15   6   18      32768
C8           21   8   24    2097152
D8           20   8   24    1048576
C2^3         19   8   24     524288
```
C4 extra supports (row-major hexadecimal bitmasks): 1842,4218,8421,2184,8282,4141,50a0,5050,a0a0,a050,2828,a05,a0a,505,50a,1414. Thus 3,736,328 exact distinct-output controls, including zero. In particular the smallest non-group-line equality after order3 is cyclic4, not V4, even though both are group tables. The rank difference tracks the Hom register, not the minimum support after order4.

## Archive roots
- [March Walsh difference formula/J decomposition](https://github.com/eliottcassidy2000/math/commit/8ff6de350515ba64f5940cdc3d21885e2064b630): homomorphism kernel becomes rank difference of actual table span.
- [July THM1935 quaternion wall](https://github.com/eliottcassidy2000/math/commit/3ede41e9c5c51161f08ec61bb7e76fc39ff26a11): genuine small-order threshold followed by universal rigidity.
- [June tournament simplex/polygon and dihedral parity](https://github.com/eliottcassidy2000/math/commit/eb67d0aafa5515849cd995de72555e4bef56e75e): odd/even planes need different certificates; here they coincide in the result through different proofs.
- [Our odd-order group wall](https://github.com/eliottcassidy2000/math/commit/446cf9b8b514ea08a2a629e770d010c00324d1e7) and peer [permutation marginal support](https://github.com/eliottcassidy2000/math/commit/080d730b4837387e519363d67d1f2519b83bc161): characteristic- and carrier-dependent support cutoffs; the actual group product gives a stabilizer certificate. No claim about Moore existence or cryptographic applications.
