# A noncyclic shear source rules out abelian phases in a twisted 2-kernel loop

[Euler's rank budget](https://github.com/eliottcassidy2000/math/blob/d567ad9ec256cd634d356f51519852fc2aa74326/research/euler-twisted-kernel-abelian-return-rank-budget.md) requires a large abelian phase in the twisted 2-primary recurrence
```
P' = Hom(D,Z(P)) ⋊ Aut(P).
```
There is a sharper dichotomy: **if D is noncyclic, or D≅C₂, no abelian phase occurs at all in a nonconstant periodic 2-kernel loop.** The only possible nontrivial shear sources for abelian return are cyclic of order at least four.

## The repeated-factor obstruction

Suppose A is abelian in a nonconstant periodic sequence. Euler's predecessor lemma makes its predecessor P nonabelian; the automorphism group Aut(P) is abelian, the action on the shear factor is trivial, and Z(P) has at least two invariant factors. Thus
```
A ≅ Hom(D,Z(P)) × Aut(P).
```
Also A must have pairwise distinct cyclic exponents. If two equal factors occur, the order-three matrix on those two coordinates embeds into Aut(A), hence into the next twisted kernel, contradicting that it is a 2-group.

If D and Z(P) each have two or more factors, take the least cyclic exponent among source and center. It occurs at least twice among the pairwise minima defining the cyclic factors of Hom(D,Z(P)): if it is a source exponent, pair it with every target; if it is a target exponent, pair it with every source. This forces a repeated factor in A, impossible. If D=C₂ then *all* shear factors are copies of C₂, at least two of them, again impossible.

## Necessary data in the cyclic exception

Write D=C_(2^b), b≥2, and let a_1≤⋯≤a_t be the exponents of Z(P). Then
```
a_1 < ⋯ < a_(t−1) < min(b,a_t),     2 ≤ t ≤ b,
```
and none of the numbers min(b,a_j) can be a cyclic exponent of Aut(P). These are direct consequences of requiring every factor of A to have a different exponent.

Moreover Ω_b(Z(P)) lies in the Frattini subgroup Φ(P) (Ω_b means the central elements killed by 2^b). The abelian output implies that all automorphisms of P fix Ω_b(Z(P)) pointwise, because this is precisely the range of possible images of a generator under maps from D. If z in that subgroup were outside Φ(P), choose a homomorphism P/Φ(P)→C₂ nonzero on z, and use a nonzero central involution as the shear output. All central involutions lie in Φ(P) by the rank-six predecessor lemma, so this shear is an automorphism but moves z, a contradiction.

Finally the remaining nontrivial cyclic case would give A at least eight generators. If its exponents are e_1<⋯<e_r with r≥8, then its successor has log₂ order
```
∑_(i=1)^r (2(r−i)+1)e_i − r + ∑_(i=1)^r min(b,e_i)
      ≥ (1²+⋯+8²−8) + (1+2·7) = 211 .
```
Here the first sum is the ordinary automorphism count and the second the shear count. This adds necessary conditions, not an existence or nonexistence theorem for the remaining cyclic sources, and not a Collatz equivalence.
