# Moving Frobenius orbits obstruct Schur descent beyond the quadratic field

The [fixed-eigenline obstruction and quadratic construction](https://github.com/eliottcassidy2000/math/blob/e597772bd779d87c46e7444d39a8ac7f22c4ba54/research/schur_frobenius_descent_obstruction_finite_extensions_20261214.md) treat different base congruence classes. For p=2 mod 3, the quadratic trace-one construction succeeds. But when doubling has odd order and v₃(p+1)=1, it succeeds **only at even degrees not divisible by 3**, despite the existence of unrestricted perfect packings at every even degree. The obstruction at degrees divisible by six consists of *moving* orbit classes; the fixed slice has no cardinality obstruction.

## A rotating packet would need the missing sign

Let p be odd with p=2 mod 3, H=<2> in F_p^×, h=|H|, and work on the quotient F_(p^n)^×/H. Let a 3-power Frobenius automorphism τ induce a cycle of length three on a Schur packet, with representatives x,τx,τ²x. Since τ³ fixes [x], it sends x to λx with λ in H. Because τ is 3-primary, fixes H and 3 does not divide |F_p^×|, this forces λ=1. Thus τ³x=x.

Rotate the choice of x so that a literal Schur witness is αx+βτx=γτ²x, where α,β,γ belong to H. The minimal annihilating polynomial of x under τ over F_p divides X³−1 and is not X−1 (the quotient class moves). Since p=2 mod 3, X²+X+1 is irreducible, so it must divide α+βX−γX². Comparing coefficients gives α=β=−γ. In particular **if h is odd, the rotating packet is impossible**. More generally the only possible rotating packets in this congruence class are trace-zero triples with −1 in H; conversely a moving triple x,τx,τ²x with τ³x=x and trace zero does give a Schur packet if −1 is in H. Thus the sign obstruction is exact for one 3-cycle.

## Every moving length has its own budget

Write n=3^e m with 3 not dividing m and let σ be the order-3^e Frobenius over F_(p^m). Suppose h is odd. In an equivariant matching, any element of the 3-group stabilizing one vertex of a packet stabilizes that packet and fixes its other two vertices (its action on two points is trivial). Thus the vertex stabilizers inside a matched triple coincide. The packet stabilizer cannot be larger than that common stabilizer: an enlargement would induce a three-cycle, forbidden above. Therefore a packet through vertices of orbit size 3^j consumes, together with its full σ-orbit, exactly 3^(j+1) vertices of **that same layer**—equivalently, exactly three σ-orbits. This accounting is stronger than an undifferentiated congruence on total unmatched classes.

For j>=1 the number N_j of vertices of orbit size 3^j is
```
N_j = (p^(m 3^j) − p^(m 3^(j−1))) / h.
```
Indeed any 3-power Frobenius that fixes a quotient class already fixes its representatives, by the same coprime scalar argument. In particular at even m, put A=p^m and b=v₃(p+1). By the geometric sum / lifting-the-exponent identity, v₃(N_j)=b+j−1. If b=1 then, with c=(A−1)/3,
```
N_j / 3^j = 2c/h mod 3, for every j>=1.
```
To see the residue, write B=A^(3^(j−1))=1+c·3^j mod 3^(j+1), use A^(3^j)−A^(3^(j−1))=B(B²−1), and divide by h. Let r be the least residue in {1,2} of 2c/h. Then a σ-invariant matching leaves **at least r·(3^(e+1)−3)/2 vertices**, with r·3^j independently forced in each moving layer. This is an upper bound on achievable packing, not a matching construction attaining the bound.

## Classification at b=1 and first example

- Odd n: the number of quotient classes is not a multiple of three, so there is no perfect packing of either kind.
- Even n with e=0: the quadratic trace-one seed works in F_(p^n), since the cubic character restricts nontrivially to the quadratic subfield when 3∤n/2; its Frobenius-invariant kernel translates partition the quotient.
- Even n with e>=1: the moving-orbit budget above forbids perfection, but unrestricted perfection still follows from the [finite-field palette theorem](https://github.com/eliottcassidy2000/math/commit/03b5f42699ffdcfb848290c7b06bdec9f2b0fc5b).

At p=23, h=11 and b=1. In F_(23^6), there are 13,457,808 quotient classes: 48 fixed under the order-three subgroup and 13,457,760 moving. The latter comprise 4,485,920 length-three orbits, which equals 2 mod 3. Thus at least **six moving vertices** must go unmatched, although the quadratic slice packs and the full space packs without equivariance. In degrees 2·3^e this lower bound is 3^(e+1)−3. At b>=2 the new divisibility budget vanishes and this proof does not decide existence. Likewise it does not preclude other obstructions when h is even.

This is finite Frobenius-equivariant matching, not cohomological descent or a construction of an absolute shtuka.
