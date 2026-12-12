# Two-sided trace flags improve the weighted path field-size bound

Extend [Hadamard's trace path construction](https://github.com/eliottcassidy2000/math/blob/8c5e544d281f2e7302e99212ba97deb3be937e7f/05-knowledge/results/hadamard_symmetric_cubic_contacts_and_path_realization_20261212.md) and [Euler's linear field-size bound](https://github.com/eliottcassidy2000/math/commit/f32c00ab89e7c4626ad88ba0e615167959a150b7). For a monic irreducible f of degree d≥3 over the even field F_Q, let
```
h=floor((d+1)/2),  l=d−1−h.
```
A symmetric weighted path realization exists whenever
```
(1−1/Q)^h + (1−1/Q)^l > 1−Q^(−d).
```
In the growing-field regime this reaches d≤(2 log 2−o(1))Q, improving the Q≥d threshold. For example Q=8 reaches d=11. It is a sufficient condition, not a nonexistence claim beyond it; the binary Cattell–Muzio theorem cited in Euler's note separately handles Q=2. For d=3 the path formula remains the stronger full count.

## The two half-flags

In E=F_Q[alpha], write V_i=span(1,alpha,...,alpha^(i−1)) and b_beta(u,v)=Tr(beta uv). For uniform beta in E the first h Gram determinants are simultaneously nonzero with probability exactly (1−1/Q)^h. To see this, use the trace moments m_j=Tr(beta alpha^j). The first 2h−1 moments are independent uniform because 2h−1≤d. Once the (i−1)st Gram determinant is nonzero, the ith determinant is linear with nonzero coefficient in the fresh moment m_(2i−2); in a Hankel matrix that variable occupies only its last diagonal. Thus each step has conditional probability 1−1/Q. The same count holds for each shorter initial prefix.

For beta≠0, V_i is nondegenerate iff its b_beta-orthogonal complement is nondegenerate. By Lagrange interpolation (compare the leading coefficient of X^j in interpolation on the conjugates of alpha), Tr(alpha^j/f'(alpha))=0 for 0≤j≤d−2. Consequently
```
V_i^perp = (beta f'(alpha))^(−1) V_(d−i).
```
Its pairing is b_beta' with beta'=beta^(-1) f'(alpha)^(-2). That transformation permutes E*, so the last l determinant tests have the same probability as the first l. Each nonempty set of prefix tests already excludes beta=0; for d=3, where l=0, the last condition is empty and the stated inequality still suffices. For h,l≥1, the two subsets of E* have exact sizes Q^d(1−1/Q)^h and Q^d(1−1/Q)^l. They intersect if their total exceeds Q^d−1. This yields the sufficient condition and an explicit lower bound for the number of realizations on a fixed oriented path by dividing the excess by Q−1 (trace forms modulo scalar, by Euler's bijection).

On the intersection all d−1 prefix determinants are nonzero and the full trace form is nonsingular. The Gram–Schmidt construction gives an orthonormal power basis. Multiplication by alpha is symmetric and increases the power filtration by one, hence tridiagonal with every subdiagonal nonzero by irreducibility. The number of contacts is exactly d−1, so the universal connectivity lower bound is attained.
