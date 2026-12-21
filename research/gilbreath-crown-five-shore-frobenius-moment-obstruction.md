# The 3→5 crown transition: a split defect is forced, then fourth moments rule it out at prime order

This extends the [three-element Fano rigidity](https://github.com/eliottcassidy2000/math/blob/bd9a226666ce0df13e9ad76b3c9f6d506018486d/research/gilbreath-cyclic-exact-two-crown-prime-obstructions-through31.md) and the odd product construction. Here the multiplicity is four, not two: the shore has size 5 and the complement equation is the natural five-term analogue of the Fano triple. 

**Theorem.** No binary disjoint A,B⊂C_p at any odd prime p has |A|=5 and A^-B=4(J−1). Thus the five-term almost-partition translation mechanism never gives a prime-order exact-four crown, whereas the three-term exact-two mechanism gives precisely C7.

## Frobenius defect
Put C=G∖B. Then A^-C=J+4[0], |C|=m=(p+4)/5. Augmentation requires p≡1 mod5, so p≥11. Identify the additive group with F_p and translate A,C together so A_1=Σ_{a∈A}a=0; the first moment of the cross-correlation gives C_1=0 (5 is invertible).

For every s=2^k mod p, (sA)^-C≡J mod2. This follows by multiplying in F2[G] successively by the odd-augmentation factors (2^j A)^- and using Frobenius. The integer coefficients lie in {1,3,5} because the shore has five sites, and their total is p+4. Thus
    (sA)^-C = J + 2 D_s
with D_s a nonnegative integral mass-two measure. First moments give Σ_x x D_s(x)=0 (the group sum is zero). Therefore either D_s=2[0] or D_s=[z_s]+[-z_s] with z_s nonzero. Allow z_s=0 to cover both. In the 3-term case there was only one defect, necessarily pinned; in the 5-term case the only new freedom is a *paired* defect.

## The second and fourth moments close the split

Let A_j=Σ a^j, C_j=Σ c^j in F_p, A_0=5,C_0=m. For k=2,4 the group sum Σ_{x∈F_p}x^k=0 as p≥11. The original convolution has only its four excess counts at zero, so its corresponding moments vanish. The second moment gives 5 C_2+m A_2=0. Subtract the original from the s-dilated equation; at k=2:
    4 z_s² = m(s²−1) A_2.
At k=4, the odd cross terms vanish because A_1=C_1=0:
    4 z_s⁴ = m(s⁴−1) A_4 + 6(s²−1)A_2 C_2.
For s²≠1, substitute z_s² and C_2 and divide by m(s²−1). Using m=4/5 in F_p yields
    (s²+1) A_4 = (s²+5) A_2²/5.
Take s=2 and s=4. Their squares are distinct (p≥11) and neither is 1 (p≠3,5). Subtraction gives A_4=A_2²/5; substitution gives 4 A_2²/5=0. Thus A_2=0, and every D_s collapses at zero.

## Integral lift and the final orbit obstruction

In particular (2A)^-C=A^-C. Convolution by C is invertible over Q[C_p], because all Fourier evaluations of A^-C are nonzero (trivial: p+4, nontrivial: 4). Hence 2A=A as literal sets. Applying doubling to the original equation now similarly gives 2C=C.

Let f=ord_p(2). Every nonzero doubling orbit has length f. Since A has five elements, f divides5 if 0∉A, or4 if 0∈A. Since p≥11, f cannot be 1,2,4 (those orders force divisors of 1,3,15), so f=5 and p=31. But then |C|=(31+4)/5=7, while a doubling-invariant C is a union of five-cycles and possibly the fixed zero, so its cardinality must be0 or1 mod5. Contradiction.

This is a proof from an exact all-order marked defect: characteristic-two Frobenius, integral mass, first moment, second and fourth moment, and then actual integral comparison invertibility. In the 3→5 jump the defect can split from one pinned point to a converse pair, but the next even moment prevents that freedom at prime order. This faithfully mirrors the user's tournament self-converse/pairwise-converse and tensor higher-order read theme without identifying graph degree with group order.

## Weaker prime sieve, independently checked

Before imposing the fourth moment, if A_2≠0, the second moment implies χ(s²−1) is constant for every s in H=<2> except ±1. If −1∈H, the defect collapses there, forcing −A=A; two distinct elements a,b then give two terms at shift −a−b, forcing every such pair sum zero, impossible. Hence H odd. Comparing s and s^-1 forces χ(−1)=1; and χ(2)=1 since H odd. Together with p≡1 mod5 this requires p≡1 mod40. Squaring permutes H, so χ(h−1) is constant on H\{1}; H consists of squares and is a clique or independent set in the Paley graph. For the symmetric quadratic-character matrix Q, Q²=pI−J. Applying that to the centered indicator of H gives |H|≤√p. An exact finite sieve through 10^7 had 41,387 primes in the required progression, 46 with odd order≤√p, and zero with constant character. The fourth-moment proof supersedes the finite sieve, explaining why its apparent arithmetic hurdle was so strong.

No inference about Gilbreath's infinite prime-gap conjecture or arbitrary nontranslation covers is claimed.

## Beyond prime order: squarefree exponent, no 3-torsion

The five-shore obstruction also holds on every finite abelian group of odd squarefree exponent with no 3-torsion. Indeed augmentation still forces 5∤|G|. Center by division by5 in G. The entire Frobenius defect argument holds at group level: D_s=2[0] or [z_s]+[-z_s] since its group-valued first moment vanishes.

For any surjective homomorphism L:G→F_ell, ell≥7, apply the second/fourth moments to L(a),L(c), retaining multiplicities (distinct group sites can have the same L value). The uniform group-sum moments vanish, since each fiber contributes the same number and sums of powers through four vanish in F_ell. Also |C|≡4/5 mod ell. Thus exactly the same equations imply Σ_a L(a)^2=0 and L(z_s)^2=0, hence L(z_s)=0. Since the exponent is squarefree and every prime divisor is ≥7, these maps jointly separate all group elements, so z_s=0 in G. This is the correct simultaneous use of the *same* marked integral defect across local realizations.

Convolution now forces 2A=A,2C=C. A nonzero orbit of doubling of length≤5 has period dividing one of 2,3,4,5; its element order divides 3,7,15,31 respectively. Excluding 3 and 5 torsion, only orbit lengths3 and5 remain (length1 only zero). A set of size5 cannot partition into lengths3 and5 and at most one fixed zero except as a single 5-cycle. Thus A lies in a cyclic subgroup H of order31. Summing A^-C=J+4[0] over any outside coset of H would require 5|C∩coset|=31, impossible. Therefore G=H, and the cardinality obstruction |C|=7 returns.

The proof does not yet cover prime-power torsion of higher exponent or 3-primary factors: the projection moments there kill the residue of the defect, not necessarily its integral depth. Keeping that marked local defect is the next natural extension.

## Universal odd-shore rigidity and the missing order21 construction

This supersedes all preceding restricted-group obstructions by using the Fourier comparison in the very same frame. Let G be any finite odd abelian group, |A|=a odd≥3, and suppose A,B disjoint binary sets with A^-B=(a−1)(J−1). Set C=G∖B and m=(a−1)/2. Then a|(|G|−1), so center both sets by division by a in G. The exact integral comparison is A^-C=J+(a−1)[0]. Frobenius modulo2 gives (2A)^-C≡J. As the coefficients are nonnegative odd integers and their sum is |G|+a−1, write (2A)^-C=J+2D with D a nonnegative integral measure of total mass m.

For each nontrivial complex character χ, the exact equation gives ̅Â(χ)Ĉ(χ)=a−1. The dilated equation gives ̅Â(χ²)Ĉ(χ)=2D̂(χ). By the triangle inequality |D̂(χ)|≤m, so |Â(χ²)|≤|Â(χ)|. Squaring permutes characters since |G| is odd. Traverse each *finite orbit*: equality must hold at every step. Thus every χ has |D̂(χ)|=m, including the trivial character. Equality in the triangle inequality implies that all positive-mass sites of D have the same value under every character. Characters separate G, hence D=m[z] is concentrated at a single site.

Consequently (2A)^-C is the translated original comparison by z. Invertible convolution by C gives 2A=A−z. Both A and 2A are centered, and a is invertible on G, so summing these sites forces az=0 hence z=0. Therefore 2A=A and likewise 2C=C. This proves **universal literal doubling invariance** for every odd shore of multiplicity one less than its size. It avoids projecting away any prime-power defects. Also A generates G: outside the subgroup generated by A, the coset sum of the convolution would require a times an integer to equal the subgroup order, impossible as a is coprime to |G|.

Now specialize to a=5. The group has no 5-torsion; its nonzero doubling orbits of lengths≤5 have true lengths 2 (order3), 3 (order7), or 5 (order31). Length4 would require order dividing15 and hence only order3, which has actual length2. Zero is the unique fixed site. The five sites fall into one of:
- 5-cycle: G=C31; C has size7, incompatible with doubling invariance.
- 2-cycle + 3-cycle: G=C3×C7≅C21; C has size5, and C contains A, so C=A. **This case exists.**
- two 2-cycles + fixed zero: G=C3², of order9, violating |G|≡1 mod5 (one subgroup C3 has only one nonzero pair).

In G=C3×C7 let
    A = {(1,0),(2,0),(0,1),(0,2),(0,4)}.
Differences among the 3-element Fano orbit hit each nonzero C7-axis point once. Differences within the two-element C3 orbit hit its two nonzero points once. The ordered cross-differences hit all twelve mixed points once, because {1,2,4} and its negatives partition C7 minus zero. Thus A^-A=J+4[0], and with B=G∖A we obtain A^-B=4(J−1). In cyclic coordinates A={7,14,15,9,18} (CRT residues), and all 21 translates are a rank-optimal exact-four crown. Up to translation and automorphism this is the unique odd-abelian five-element-shore construction. The earlier flip at 3→5 is therefore not just a prohibition: it is a forced joining of the 3-clock and 7-clock into 21. The cyclic prime obstruction and all no-3-torsion obstructions are special cases.

This also strengthens the Fano triple theorem conceptually: one marked global comparison and the finite Frobenius orbit prevent the defect from spreading at all. The earlier fourth moment was one way to kill the pair in residue fields; the orbit norm equality is a direct integral lift.
