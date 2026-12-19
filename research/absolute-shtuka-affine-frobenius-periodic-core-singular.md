# Singular affine Frobenius clocks have an exact persistent module

The [trace-compatible normal-basis model](https://github.com/eliottcassidy2000/math/blob/5ef98303c40dd4394c975d05ed230413f9ca61cb/research/absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) identifies the local equation Az−σ(z)=c with periodic points of T(x)=Ax−c at each precision over Z_p. When A is singular or merely noninvertible modulo p, the persistent state space can still be read directly from the mod-p matrix. Its dimension, not the rank over Q_p, gives the exact number of states.

Write the characteristic polynomial modulo p as X^b G(X), G(0)≠0, where b is the multiplicity of zero. There is an integral A-invariant direct sum L=L_0⊕L_× with ranks b and r−b, A invertible on L_×, and A^b L_0⊂pL_0. Consequently for each precision k≥1 the periodic points form exactly the affine coset
```
x_* + L_× mod p^k,   x_* = −(I−A|L_0)^(-1)c_0,
```
where c_0 is the L_0 projection of c. There are p^((r−b)k) points, all lift compatibly, and reducing a point's precision removes exactly r−b free base-p digits. Every orbit enters this periodic part within bk updates. The bound bk is sharp uniformly over A of this type.

**Proof.** Lift the relatively prime monic factors X^b and G by Hensel factorization of the characteristic polynomial. Their resultant is a unit, so Bézout and Cayley–Hamilton split L into the kernels of the lifted factors, integrally and compatibly with reduction. Over F_p the X-primary part has dimension b and is killed by A^b; on the other part A is invertible. Thus (A|L_0)^(bk)≡0 mod p^k. The geometric series makes I−A|L_0 invertible, and after translating to its unique fixed point the map is just A on L_0. Its only periodic point at each finite precision is zero: if A^j y=y then iterate until a multiple of j is at least bk. On L_× the affine map is a permutation of the entire finite module, so all points are periodic. For sharpness take L_0 with A cycling b basis vectors and multiplying one leg by p, hence A^b=pI. A suitable starting basis vector is still nonzero mod p^k after bk−1 updates.

**A finite descent check.** If the fixed affine return on L_× acts with some bounded degree e on an entire lifted coset at every precision, then its e-th power is literally the identity over Z_p: equality at all precisions is equality of both its linear and translation parts. For a *single* tower the exact finite degree instead tests that point, not the full permutation. As a simple illustration A=diag(p,1), c=(1,1) has rank two over Q_p but just p^k compatible periodic states at depth k; each has exact period p^k, while the contracting coordinate is forced integrally as −1/(1−p). It contributes no branch choices.

This does not establish arithmetic Frobenius or descent across different primes.
