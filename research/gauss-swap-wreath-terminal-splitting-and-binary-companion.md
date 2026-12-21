# A one-step splitting formula at a repeated-simple swap terminal

Let S be a nonabelian complete simple group with trivial Schur multiplier, D=S×S, and T=D⋊C2 the swap wreath product. Suppose H=Aut(G) contains a normal copy of D with H/D abelian. Then the two factors lift to one characteristic copy of D in G, and there are a finite group B and homomorphism rho:B→C2 with
```
G ≅ D⋊_rho B,       Aut(G) ≅ T × Aut(B,rho).
```
The theorem removes the coupling between the swap packet and its companion at this rung. It does not assert that later Aut steps keep them split. This is a repeated-factor analogue of the [distinct simple product test](https://github.com/eliottcassidy2000/abstract-structures/blob/ab722f1b97c77fb8321740e790ff1eb1922aa9c0/abstract-concepts/automorphism-tower-product-of-nonlinear-simple-terminal-basins.md).

## Lift both simple factors at every backward step

We use [Hardy's ring proof](https://github.com/eliottcassidy2000/math/blob/a3a8185d7a209a758791c82aa2eb1f84590d469f/research/hardy-mathieu-terminal-no-nilpotent-entry.md): for any finite group G the central automorphism group C_Aut(G)(Inn(G)) has only PSL groups over finite fields as nonabelian composition factors. Our S is not one of these. In dimension ≥3 the graph involution is outer (it exchanges common-image and common-kernel transvection families, distinguished by image-span dimension); in dimension 2 odd characteristic the projective nonsquare determinant map is outer; in dimension 2 even characteristic over F_(2^f), f>1, field Frobenius is outer because a determinant-one companion matrix can have trace not fixed by Frobenius. The remaining cases are solvable.

Suppose H=Aut(G) has a normal D and H/D abelian. Put I=Inn(G), normal in H. Then I∩D is normal in D and is a product of some of the two simple factors. If a coordinate S_i were missing, it would centralize I: conjugation by x∈I permutes the factors of D, and for y∈S_i the commutator x y x⁻¹ y⁻¹ lies in I∩D. Its i-coordinate forces x to fix y (if x moved the factor, that coordinate would be y⁻¹). But then S_i is a nonabelian composition factor of C_H(I): C_H(I)∩D is normal in C_H(I), and S_i is a direct factor of that intersection. This contradicts the central-automorphism lemma. Hence D≤I. Since H/D is abelian and D perfect, I'=D is characteristic in I.

The inverse image E of D in G is therefore characteristic and a central extension of D by Z(G). The Schur multiplier of D is trivial because those of the perfect factors are trivial (there is no cross term from their abelianizations). Thus E splits as Z(G)×D; its derived subgroup is the lifted copy of D and is characteristic in G. Let B=G/D. The natural map into Aut(D)×B is injective: a member of D centralizing D is trivial. Its image is the entire fiber product over Out(D)=C2: for each b one lift supplies one compatible automorphism, and multiplying by D supplies all the others. Since Aut(D)=D⋊C2 has a literal swap section, G=D⋊_rho B for the resulting map rho:B→C2, initially with B not assumed abelian.

## One genuine successor and its remaining twist

For G interpreted as the fiber product with characteristic D, an automorphism is exactly a pair (alpha,beta) in Aut(D)×Aut(B) such that rho∘beta is rho conjugated by the outer class of alpha. This follows by applying the compatible pair coordinatewise to the fiber product, and the two induced maps determine the original map. Since C2 is abelian there is no compatibility constraint on alpha, and Aut(G)≅T×Aut(B,rho). In particular putting B=C2 with rho=id shows T complete (its D is characteristic because it is the derived group and T is centerless).

The subsequent twist in T×N is real. If T×N reaches T, its displayed centerless T injects into the terminal along the natural maps and thus maps onto it. The commuting N is killed by the composite and is nilpotent. Then N is characteristic as the solvable radical, since T is radical-free: a normal solvable subgroup of T intersects D trivially, centralizes D, and hence is trivial. This time automorphisms of T×N may mix the factors through a homomorphism T→Z(N), which factors through T/D=C2. Restricting to N and reducing mod N gives a split map to T×Aut(N); the kernel is Hom(C2,Z(N)). Explicitly,
```
Aut(T×N) ≅ T × ( Z(N)[2] ⋊ Aut(N) ).
```
Thus the remaining local problem is the modified nilpotent companion map W(N)=Z(N)[2]⋊Aut(N), not ordinary Aut(N). For odd-order cyclic N one has W(N)=Aut(N) at that step, but the next companion can already have even order. This is the exact difference from the [complete simple counterpart](https://github.com/eliottcassidy2000/math/blob/f6e2c833c703da07f7f95ffe23244c425611152f/research/gauss-mathieu-m11-entire-stopping-basin-decidable.md), whose perfect fixed factor has no homomorphism into a center. At 2 this remaining twist can stop a trivial countdown: W(C2)=C2 even though Aut(C2)=1.


## The even-abelianization trap and full basin

More generally if Q is any finite complete radical-free group, and an ordinary tower at Q×N eventually returns to Q, its centerless copy of Q survives the composite, so the companion N is nilpotent. It is then the characteristic solvable radical, giving
```
Aut(Q×N) ≅ Q × ( Hom(Q_ab,Z(N)) ⋊ Aut(N) ).
```
The proof is exactly the restriction-and-quotient argument above, with the central twist now read on Q_ab. A group with trivial Aut is either 1 or C2 (it is abelian by the inner test; inversion forces exponent two; then its general linear group must be trivial). Therefore if Q_ab has even order, the next companion is trivial **only when N was already trivial**: the lone candidate C2 retains a nonzero central twist. This prohibits any padded entry into Q at any depth.

Apply to T, which is radical-free complete and has T_ab=C2. A predecessor of T whose next group has the form T×N must have N=1. For an immediate predecessor the lifting formula gives Aut(B,rho)=1. Its subgroup Inn(B) is trivial since inners fix rho; thus B is abelian. Inversion fixes rho, so B is elementary binary, and either rho=0 and rank is 0 or 1, or rho is nonzero and rank is 1 (a nonzero covector has a nontrivial stabilizer in every larger binary dimension). This gives just T, D, D×C2. Neither of the latter two can have a predecessor: the lifting formula would put a copy of T in its Aut; D is too small and D×C2 has the same order as T but nontrivial center. This recovers [Hadamard's independently obtained three Mathieu seeds](https://github.com/eliottcassidy2000/math/blob/2d76781037d28eaba28f861ddcbe318486f841e3/research/hadamard-aut-double-simple-wreath-terminal-exact-basin.md), extends them to every S here, and explains the obstruction without relying on the exact three-seed census: the swap bit continually supplies a central map into any last surviving binary companion.


## Exact padded basin for every complete radical-free Q

The companion formula actually decides the entire **direct-product** entrance test for any such Q, not just those with even abelianization. Write A=Q_ab. If |A| is even, only N=1 survives the test as proved above. If |A| is odd, then Q×N reaches Q exactly when N=C_m is cyclic and the ordinary totient chain from m stays in cyclic-unit orders, avoids every prime divisor of |A| at *every* rung, and ends at one.

Indeed a companion orbit reaches one only if each rung is cyclic: when the next companion is cyclic its quotient Aut(N) is cyclic, so N itself is cyclic by the inner and opposite-shear tests. Now take N=C_m. If some odd p divides both |A| and m, Hom(A,C_m) has a nontrivial subgroup of order p. Inversion in Aut(C_m) acts nontrivially on it, so the next companion is nonabelian: an eventual arrival is impossible. If there is no shared prime the central term is zero, and the companion advances by exactly one ordinary cyclic unit-group step. Induction proves necessity and sufficiency. This argument uses the nilpotent radical recognition provided by eventual return; conversely on any accepted cyclic chain every rung is nilpotent, so the formula applies throughout.

For a concrete phase split, an odd |A| divisible by 3 admits at most the eleven companion orders 1,2,4,5,10,11,22,23,46,47,94. The [cyclic terminal tree](https://github.com/eliottcassidy2000/math/blob/1e6cd62445a0eaa4aa4c7d9fe1c8e3622af48809/research/erdos-aut-trivial-terminal-full-predecessor-tree.md) loses every ternary rung and every leaf attached to one. The remaining prime branch is 5→11→23→47 in reverse order; its next candidate is 95. Other primes in |A| can only prune it further. If |A| is coprime to six, every companion C_(2·3^j) passes, giving unbounded finite countdowns. Thus the padded basin is infinite exactly when gcd(|Q_ab|,6)=1, and still decidable even then. This covers direct-product entrances only, not every nonsplit or permuting precursor of Q.
