# Pell–golden comparison order: two ramified primes and one mixed integral direction

Circular pass 65, directory 000004. Cryptographic implementation methods excluded; independent arithmetic geometry using the user's sqrt(2) recursion and golden matrix comparison.

Let s=sqrt(2), φ=(1+sqrt(5))/2 and R=Z[s,φ] inside K=Q(s,sqrt(5)). It is a free rank-four integral order with basis (1,s,φ,sφ); the two quadratic fields are distinct, giving degree four. No maximal-order assertion is needed.

The trace pairing in the separate bases (1,s) and (1,φ) has matrices diag(2,4) and [[2,1],[1,3]] respectively. Because the four embeddings of the biquadratic field factor across the two signs, the tensor basis trace Gram is their Kronecker product (up to ordering).
```
det(trace Gram)=8²·5²=1600;
Smith factors = 2,2,20,20.
```
Indeed local Smith lists (2,4) and (1,5) tensor to (2,10,4,20); grouping prime valuations gives the displayed invariant factors. The trace comparison retains two order-two and two order-twenty torsion factors; equivalently (Z/2)^2⊕(Z/4)^2⊕(Z/5)^2. This is a literal mixed-lattice defect, not a determinant-only test.

The rational quadratic legs Q(s),Q(sqrt5),Q(s sqrt5) have the combined integral lattice
```
L = span_Z(1,s,φ,s sqrt5).
```
It sits inside R with index two because s sqrt5=2sφ−s. Thus all three individual quadratic directions together still miss precisely the integral mixed element sφ=(sqrt2+sqrt10)/2. Adjoining that one generator completes the tensor order. If instead both quadratic halves are omitted, Z[s,sqrt5] has index four with quotient (Z/2)^2 (missing φ and sφ). These are exact additive index statements.

**Frobenius comparison.** At every odd prime p!=5, both quadratic polynomials are separable. Their tensor reductions are F_p^4 if both 2 and 5 are squares, and F_(p²)^2 otherwise (the tensor of two quadratic finite fields splits into two copies by the two embeddings). The Galois automorphism fixing or negating s according to (2/p) and sending φ to φ or 1−φ according to (5/p) preserves R and reduces to Frobenius modulo p. At the two bad primes:
```
R/2R = F_4[ε]/ε²,   ε=s;
R/5R = F_25[ε]/ε²,  ε=φ−3.
```
At 2, the golden polynomial x²+x+1 is irreducible and s²=0. At 5, 2 is nonsquare, and φ²−φ−1=(φ−3)² mod5. In each case Frobenius kills exactly the square-zero ideal (dimension two over the prime field) and has reduced quadratic image.

No unital ring endomorphism R→R can lift Frobenius at 2 or 5: such an endomorphism extends to a Q-field endomorphism of K, hence a finite-order automorphism; its restriction to R then has finite order, and reduction modulo p would make some iterate of Frobenius the identity, impossible on the nonzero nilpotent ideal. The multiplication-matrix perspective retains the mixed direction even where the scalar ring Frobenius lift is impossible. This is an explicit finite-order obstruction, not a global shtuka construction.

Archive: primitive cyclotomic tap precision (read at the correct layer), depth-one Witt minor reserve (ordinary support vs lifted unit), cycle Gram primary Witt mixed-bank gluing (torsion labels cannot be replaced by determinant). Gauss's coherent p-adic pulse profiles show why individual local layers need marked data; here two distinct ramified layers occur in one actual integral arithmetic tensor order and the missing mixed direction has exact index two.
