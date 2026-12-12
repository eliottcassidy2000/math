# Integral Lucas covariance for every positive integer activity

This extends [the Lucas inverse covariance](hadamard_lucas_cycle_covariance_precision_20261212.md) and [Littlewood’s uniform Smith factors](https://github.com/eliottcassidy2000/math/commit/e4dc41869b9cf2dd794d7a18d60dff92b918cd9c). Put a positive integer weight a on each occupied digit of a legal cyclic tape. Let U_0=0, U_1=1, U_(j+2)=U_(j+1)+a U_j. After separating the constant mode, the precision operator is proportional to the integer tridiagonal cycle operator

    L_a=(1+2a) I+a(S+S^T).

Its only possibly nonunit Smith factors on an m-site ring, m≥3, are

    U_m,   (1+4a) U_m.

For a=1 this recovers F_m and 5F_m. For a=2,m=8, the factors are 85 and 765; the rational neighbor reconstruction still works but its bad primes now move to {3,5,17}, rather than {3,5,7}.

## Proof

The eigenvalues λ_± of the symmetric transfer matrix satisfy λ²−λ−a=0. The ratio r=λ_-/λ_+ obeys r+1/r=−(1+2a)/a, so the previous local operator is a scalar multiple of L_a.

For a prime p|a, L_a is the identity modulo p, and U_j≡1 mod p for j≥1. Such primes see no cokernel. For p∤a work over Z_p. The cyclic recurrence for L_a is second order with unit leading and trailing terms. Eliminating internal sites leaves the closure matrix K^m−I with K a companion matrix of trace −(1+2a)/a and determinant 1, and m−2 unit Smith factors. Equivalently pick two initial sites, propagate, and impose the two periodic closing equations.

Take B=[[1,a],[1,0]]. It obeys B²=B+aI, so C=−B²/a has that trace and determinant. Its upper-right entry is −1, thus e_2,C e_2 give a unimodular cyclic basis and conjugate it to the companion matrix. The identity B^m=U_m B+aU_(m−1)I gives

    C^m−I = (−a)^(-m) U_m B^m (2B−I).

One verification: B^m−adj(B^m)=U_m(2B−I), and multiplying by B^m gives B^(2m)−(−a)^m I. This calculation keeps the integral factorization, not just determinant. Since the scalar and B^m are units over Z_p, the two factors come from U_m(2B−I). The latter inner matrix has an entry 1 and determinant −(1+4a), so its Smith factors are 1 and 1+4a. Putting the local conclusions together proves the global result.

The order-m closure presents two different sources of lost precision: the return factor U_m and an extra discriminant factor 1+4a on exactly one direction. The deterministic local transition remains invertible over the good primes regardless of how large the cyclic block is; what changes is the periodic return resonance. This is a finite mixed-characteristic test, not an absolute shtuka.
