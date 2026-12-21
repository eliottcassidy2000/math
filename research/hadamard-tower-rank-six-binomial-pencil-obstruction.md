# Rank-six seven-probe pencils: every two-term Frobenius pencil fails

[Erdős's two-border construction](erdos-automorphism-tower-two-border-seven-probes.md) closes rank five. At rank six the [corank-one pencil criterion](lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md) says that both left- and right-kernel lines of the 6×6 pencil must each enumerate all 63 nonzero vectors: one repeated kernel makes the corresponding binary linear border vanish at the sum of two inputs. This excludes a whole family of pencils independently of the border functions.

Let K=F₆₄. Consider any two-term Frobenius bilinear pencil on K,
```
P_v(x) = α v^(2^a) x^(2^b) + β v^(2^c) x^(2^d),
```
with nonzero α,β, exponents modulo six. Changing x by a Frobenius power lets b=0, d=i. For each v≠0 a nonzero kernel solves
```
x^(2^i−1) = (α/β) v^(2^a−2^c).
```
If i=0 there is never a one-dimensional kernel. Otherwise the number of solutions is either zero or gcd(2^i−1,63). Corank exactly one therefore forces gcd(i,6)=1, so i=1 or 5. Define k=(2^a−2^c)/(2^i−1) in Z/63Z and γ=(α/β)^(1/(2^i−1)). The unique right-kernel vector is r(v)=γv^k. Unless k is a unit modulo 63 there is already a repeated right kernel.

Now x=r(v)y makes the output α v^(2^a) r(v)(y+y^(2^i)). The unscaled image is exactly the absolute-trace-zero hyperplane: it has rank five and trace zero. Using the nondegenerate trace pairing, the left-kernel vector in K is therefore (α γ)⁻¹ v^−(2^a+k). If k is a unit, a and c have different parity, since equal parity makes 3 divide 2^a−2^c. But i is odd, hence modulo 3,
```
2^i−1 = 1,   2^c = −2^a,   k = 2^a−2^c = −2^a.
```
So 3 divides 2^a+k. The left-kernel map has fibers of at least three, and cannot be bordered. In fact the same left kernel occurs at v, ωv, ω²v for either nonidentity cube root ω. In characteristic two these three inputs sum to zero; any linear border would have to give three ones there, which also sum to one. This gives a three-input negative certificate for every member not already rejected on its right kernels.

The argument is invariant under independent invertible binary changes of the two input charts and the output chart. It excludes two-monomial pencils with arbitrary field coefficients, not arbitrary six-dimensional binary pencils. The common multiplicative order three is the actual obstruction; changing seam or adding a linear border cannot fix it.
