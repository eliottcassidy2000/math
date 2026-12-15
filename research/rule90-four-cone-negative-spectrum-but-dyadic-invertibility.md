# Four-cone overlap loses positivity, not dyadic information

The [triple-overlap triangular symbol](https://github.com/eliottcassidy2000/math/blob/331c8c5d66ab292730e7bff2502496bb90bceda6/research/rule90-triple-overlap-triangular-resonance.md) was a squared modulus. That is special to the triple. For four named cones, [the carry tensor](https://github.com/eliottcassidy2000/math/blob/d983f7c77263b414ef18d2d3702c7a7c6cb876a0/research/rule90-multiway-overlap-hexagon-and-exact-tensor-recursion.md) gives the single-digit symbol
```
F(z,w,v)=1+(1+z)(1+w)(1+v)+(1+z⁻¹)(1+w⁻¹)(1+v⁻¹).
```
At (i,i,i) it is −3, at (−1,−1,−1) it is 1, and at (1,1,1) it is 17. Hence on every displacement torus whose side is divisible by four, the m-digit overlap convolution has an exact negative eigenvalue: −3 if m=1, and −3·17^(m−2) if m≥2. Adding and subtracting real modes with the respective conjugate phase yields real witnesses. The constant mode is positive. Thus the pair Gram lower bound and the triple positivity do not carry automatically to the fourth-cone convolution.

Yet on any **dyadic torus**, every multiway overlap convolution is invertible even modulo 2, and its integer determinant is odd. Let G=(Z/N)^k with N a power of two. Reduce each digit symbol in the group algebra F₂[G]. The augmentation (substitute every variable equal to 1) is 1: over the integers the single-digit total is 1+2^(k+1). The augmentation ideal is nilpotent because (z_i−1)^N=z_i^N−1=0 for each i in characteristic two. Thus every factor is 1 plus a nilpotent and invertible by a finite geometric series. Their product is invertible, and so is its integral convolution matrix at every 2-adic precision. Equivalently, every dyadic Fourier multiplier is an algebraic 2-adic unit. This directly retains the signed fourth-overlap information even when it cannot be interpreted as a positive Gram.

Scope: this is exact reconstruction of a **signed input to the overlap convolution** on the named displacement torus. It neither restores a single site's integer occupancies from XOR alone nor proves an integer height bound for Gilbreath.
