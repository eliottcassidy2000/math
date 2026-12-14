# Center 23: every periodic independent port bank has a finite certificate

[The all-moduli palette bound](https://github.com/eliottcassidy2000/math/blob/032027b89df05fbaa7bea078a99ff4d42a8bb9dc/research/square_sum_center23_exact_all_moduli_palette_20261214.md) gives density 4183/5390 among congruence certificates for the center-23 square-sum port graph. The same value is now exact among **all periodically selected independent integer root sets**, even when their given period does not itself certify independence. It does not bound arbitrary nonperiodic independent sets.

Let D=2C and root t represent port t²−C. Roots a,b are in conflict exactly when a²+b²−z²=D for a nonnegative integer z. It suffices to work beyond any fixed root cutoff, since the construction below produces arbitrarily large positive, distinct roots.

## Local-to-global lemma with a free square-root sign

Suppose D>0 and has a prime p₀≡3 mod 4 to an odd exponent. Fix congruences a≡a₀, b≡b₀ mod M with no constraint on the sign of z. If the equation a²+b²−z²=D has an integral p-adic solution with those congruences at every p, it has arbitrarily large positive integer solutions (a,b,z) with a≠b and the same congruences.

**Proof.** Write U=z−a and V=z+a. Then UV=b²−D. Take a finite set S containing the primes dividing 2DM. For each p∈S choose a local integral solution; arrange U_p≠0. At a split prime if U_p=0 and V_p≠0, replacing z by −z is enough. If U_p=V_p=0, perturb b near a local root of b²=D, choose a sufficiently small nonzero U_p of fixed valuation, and set V_p=(b²−D)/U_p still arbitrarily small. At 2 make that perturbation in 2M times the local integers, so division by two preserves the congruences. At p₀ neither factor can be zero since D has odd valuation there.

Use the [Hilbert norm symbol and product formula](https://ocw.mit.edu/courses/18-782-introduction-to-arithmetic-geometry-fall-2013/196f7a627ae6d75ab009bbef96e7c8c9_MIT18_782F13_lec10.pdf). At p₀, the product U_p V_p=b²−D is a norm, so the two symbols with D coincide. Since (−1,D)_(p₀)=−1 (the odd-prime formula), replacing z by −z there changes U_p to −V_p and flips that local symbol. Neither a nor b is changed. We may therefore arrange
```
∏_(p in S) (U_p,D)_p = +1.
```
Set e_p=v_p(U_p), U₀=∏_(p in S)p^(e_p). Choose U=U₀ℓ with ℓ a positive prime outside S and with U as close as required to each U_p. This is always possible by Dirichlet: the residue conditions on ℓ, obtained from U_p/U₀ in each Z_p, are unit congruences. Choose a precision e_p+f_p on U, with f_p≥3 and f_p≥v_p(2M). This preserves the square class of each U_p. At all primes outside S∪{ℓ} both U,D are units and the symbol is +1. The real symbol is +1 since D>0. Reciprocity forces (U,D)_ℓ=+1, which, since v_ℓ(U)=1, means D is a nonzero square modulo ℓ.

Now choose b by CRT with b≡b_p modulo p^(e_p+f_p) at each p∈S and b²≡D modulo ℓ. Then V=(b²−D)/U is integral and V≡V_p modulo p^(f_p). Thus (V−U)/2 and (V+U)/2 are integers and a=(V−U)/2 has the prescribed congruence. The congruence of b is automatic. Let b grow in this CRT progression with U fixed. Then a,z grow quadratically and eventually a>b>0. This proves the lemma. No bounded-height assertion follows from this step.

The exact role of a signature mark is important: the offending ramified prime is not required to have a chosen z-class, only a and b do. The free z sign removes the possible reciprocity obstruction. This is the [marked guard discipline](https://github.com/eliottcassidy2000/abstract-structures/blob/00e52b972d2317557b0d565cd6454ea22306f5a0/abstract-concepts/rough-prime-private-port-guard.md) in reverse: the prime factor is chosen to *realize* a locally admissible contact rather than forbid stray ones.

## At center 23, one bounded precision check suffices at each prime

Here D=46 is squarefree and p₀=23 works. Given the period M, build M′ by the following prime exponents:
- at 2 take max(3,v₂(M)+1);
- at 23, if 23|M, take max(2,v₂₃(M));
- at all other primes keep the original exponent.

Then M′|184M. For a pair of root classes mod M, a solution to the conflict equation mod M′ is equivalent to a p-adic solution at every p with the prescribed a,b classes. One direction is reduction. For the other, at primes dividing M′, the starting congruence forces at least one of a,b,z to be a p-adic unit: at primes dividing D this uses precision above the valuation 1, and otherwise it is immediate. For odd p one partial derivative of a²+b²−z²−46 is therefore a unit. Vary that coordinate only and apply Hensel; the correction preserves its prescribed residue mod p^(v_p(M)). At 2 one derivative has valuation exactly 1, and precision ≥3 gives Hensel with correction starting at n−1≥v₂(M). At primes outside M′ there are no prescribed congruences and p is odd, so a p-adic solution is obtained by setting U=1 and V=b²−46. The lemma now makes the apparent conflict a genuine edge between distinct arbitrarily large roots.

Therefore every periodic independent bank of period M pulls back to a **certified** palette modulo this explicit M′: if any two lifted selected residues conflicted (including a self-conflict), their parent classes mod M would contain a literal edge by the lemma. Conversely every certified palette yields an independent bank. The densities agree under pullback. This promotes 4183/5390 from a supremum over certificates to the exact periodic optimum.

More generally the same finite refinement test works for positive D divisible to odd order by a prime 3 mod 4. For p dividing 2M with e=v_p(M), d=floor(v_p(D)/2), s=d+v_p(2), it suffices to check precision n=max(v_p(D)+1,2s+1,e+s): one coordinate has derivative valuation at most s, so Hensel yields the prescribed class. This general statement does not compute the palette optimum for other centers.

## The sign condition is real: a periodic bank at center 5 that no modulus certifies

At C=5 (D=10), take the union of root classes 1 and 35 modulo 160. Each class is internally independent. Two roots 1 mod 160 give a²+b²−10≡2 mod 5, a nonsquare. Two roots 35 mod 160 are both multiples of 5 and give a²+b²−10≡−10 mod 25, an odd 5-adic valuation.

For the cross pair a≡1, b≡35 mod 160, **every local test admits a conflict**. At 2 the local point (a,b,z)=(1,3,0) has the required classes modulo 32. At 5 take a=1,b=0 and solve z²=−9 by Hensel. At other primes there are no prescribed residues and the split-variable formula with U=1 works. Hence the cross pair survives every finite modulus, including every refinement of 160.

Nevertheless the cross pair cannot be a genuine edge. For a putative integer solution put U=z−a and V=z+a as before, so their Hilbert symbols with 10 agree at each place because UV=b²−10 is a norm.
- At 5, z≡±1 mod 5. The unit among U,V is ±2 mod 5, always a nonsquare; its symbol with 10 is −1 by the odd-prime formula. Thus (U,10)_5=−1.
- At 2, z²≡0 mod 64, so z≡0 mod 8 and U≡−1 mod 8. The symbol (U,10)_2=(U,2)_2(U,5)_2=+1 by the dyadic formula.
- At every odd p outside {5}, if 10 is a local square the symbol is trivial. Otherwise for p∤10, 10 is a nonsquare mod p, so b²−10 is a unit. Both U and V are then units and (U,10)_p=+1. The real symbol is also +1.

The product of symbols would be −1, contradicting reciprocity. Here (−1,10) is +1 at every place (10=1²+3²), so the free signs cannot repair the obstruction. This gives an actual independent periodic bank that no finite modulus certifies, but says nothing about whether the *maximum attainable densities* at center 5 differ. It also shows why replacing the marked local sign test by unmarked compactness is invalid in general.
