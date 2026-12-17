# Exact cyclic descent for the involution class of A5

This completes the nonidentity class table begun in the [odd-order A5 result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/834265f4df47c39826a3f297ad980b60afc91b16/research/chebotarev-a5-odd-classes-exact-cyclic-local-loss.md). Let L/Q be Galois of group A5, let σ be a double transposition, and put H=⟨σ⟩ and E=L^H (degree 30). Write A(X) for the count of primes of E of norm ≤X unramified in L/E with relative Frobenius σ; c₂(X) counts rational unramified primes in the involution class. Exactly
```
A(X)=2[c₂(X)+b(X)],
```
where b(X) counts rational primes p≤X whose (decomposition, inertia) pair (D,I), up to conjugacy, is one of
```
(V4,C2), (S3,C3), (D10,C5).
```
Each such prime contributes **two** marked ideals of norm p, and all other ramified primes contribute zero. D10 denotes the dihedral group of order ten. There is no residue-degree loss. This is an exact local identity, not a Lean replay or an assumption that the listed local types all occur in any given extension.

## General rational-prime counting formula

Choose a prime of L above p with decomposition and inertia D,I, and write m=|D/I| and φ for the arithmetic Frobenius generator in D/I. For a marked σ of order s in any finite Galois group G, put f=m/s when s divides m. The count of eligible E primes above p is zero if s does not divide m; otherwise it is
```
|C_G(σ)|/|D| · #{τ ∈ σ^G ∩ D : τI = φ^f}.
```
All counted norms are p^f. Indeed, the primes of L above p are the cosets gD. Their contribution requires g⁻¹σg∈D with injective image on H in D/I. In that case the relative decomposition group is H and relative inertia trivial, so each eligible L prime restricts to its own E prime (there is a unique L prime above it). The residual degree of the E prime is f, and its relative Frobenius must lift φ^f as the marked σ. The indicated equality already guarantees injectivity on H, since φ^f has order s. Each counted conjugate has exactly |C_G(σ)| conjugating elements, and membership is invariant under right multiplication by D, giving the formula. For I=1 it reduces to the [proper-power Frobenius refinement](https://github.com/eliottcassidy2000/math/blob/67a97fa7259c8134e8b1cb627fb517a264176f46/research/chebotarev-rational-base-proper-power-surcharge.md).

## Apply it to A5

Local decomposition groups are solvable, so D is proper. Its even order is 2,4,6,10 or 12: order 30 would give index two; at order 20 the Sylow 5 is normal and its normalizer in A5 has order 10. The types are C2, V4, S3, D10, A4. In the last case the five-letter action has a fixed point, since otherwise the only orbit partition for an order-12 group would be 2+3, whose even setwise stabilizer has order six. For the other small orders the group types follow from Sylow and the absence of elements of orders 4,6,10 in A5.

An even cyclic quotient that can receive the marked involution is possible only for D=C2 with I=1, or in the three ramified rows above; A4 has no even cyclic quotient since its commutator is V4. In each row the quotient is C2 and f=1. All members of the nontrivial coset are involutions: one element for C2, and respectively 2,3,5 for the ramified rows. There is just one involution conjugacy class in A5 and its centralizer has size four. Thus 4/|D| times the coset size is exactly two in each row. In the tame S3 and D10 rows one can prefilter further: p≡−1 mod 3 or mod 5 respectively, since the nontrivial quotient acts on cyclic inertia by inversion and tame Frobenius acts by p-power. These congruences are necessary conditions only; they do not replace the local pair test, and the wild primes 3 and 5 are not subject to them.

## Discriminant and witness bookkeeping

The ramified rows spend at least 14, 20, 24, respectively, in v_p(disc E), without assuming tameness. The tame conductor index is 30 minus the number of inertia orbits on G/H, and the wild part is nonnegative. An inertia involution fixes 4/2=2 cosets, leaving 14 two-cycles; inertia C3 and C5 act freely, with 10 and 6 orbits respectively. Hence the relative loss can be charged by distinct rational primes with these weights, not an undifferentiated ideal count. For a rational witness avoiding primes dividing an integer r, the [same abelian lower input](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9b47e436eacf365585/research/heraclitus-chebotarev-directed-cyclic-transfer.md) with constant C suffices whenever
```
integral_2^X dt/log t >
  C sqrt(X) [2 log|disc E|+60 log X] + 4[b(X)+ω_X(r)].
```
Here ω_X counts excluded rational primes ≤X. The factor four comes from s=2 in the analytic input and two E ideals per rational prime in the exact transfer. This preserves, rather than proves, the same abelian hypothesis.
