# The wild ternary conductor sees the discriminant digit that Smith misses

[The crossed-order discriminant law](hodge-mumford-crossed-order-discriminant-law.md) gives the same additive defect at wild discriminant exponents d=3 and d=4. The conductor of the very same normalized spectral order distinguishes them: its cubic-coordinate exponents are **6, 5, 7** for d=3,4,5 respectively.

Use the [odd-prime description](fermat-mumford-crossed-spectral-order-general-odd-primes.md) of the wild triple, after splitting off the singleton cubic factor which is already maximal. Let O=O_F⊗Z₃, let π be a uniformizer, put τ=Tr/3 and s=2+a, with a=0 for d=3,4 and a=1 for d=5. The remaining order inside A=Z₃×Z₃×O is
```
R = {(u,u+3v,u+w) : u,v∈Z₃, w∈J},
J = 3ker(τ) + 3^s Z₃.
```
Its conductor is the largest A-ideal contained in R, hence the product of the largest coordinate ideals supported on the three shores. Testing the two isolated rational coordinates gives 3^s Z₃ and 3 Z₃ respectively.

For the cubic coordinate rewrite J={z∈3O : τ(z)∈3^s Z₃}; this uses τ(1)=1. An O-ideal I lies in J exactly when I⊂3O and Tr(I·O)⊂3^(s+1)Z₃, since I is closed under multiplication by O. The trace-dual definition of the inverse different identifies the largest such ideal as
```
I = 3O ∩ 3^(s+1) D_F^(-1) = π^[3(s+1)−d] O.
```
The last exponent is always greater than three in the cases at hand; Tr is the actual local field trace. Thus the complete conductor on the triple is
```
d=3 : (3²,3,π⁶)
d=4 : (3²,3,π⁵)
d=5 : (3³,3,π⁷).
```
The omitted singleton cubic coordinate carries the entire O ideal. Reducing the triple order modulo its conductor gives ring cardinalities 3⁴,3³,3⁵ respectively: the ambient quotient has 3^(s+1+exponent) elements and the additive index of R is 3^(s+3). In particular the equal wild Smith groups at d=3,4 do not hide the distinction once the actual conductor is retained. This uses the marked trace pairing in the same way as an integral overlap certificate, but does not identify the coefficient order with any geometric integral cycle image.
