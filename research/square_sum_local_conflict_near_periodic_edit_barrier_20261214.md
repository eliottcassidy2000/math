# A locally admissible pair forces almost linearly many deletions

[The periodic local–global theorem](https://github.com/eliottcassidy2000/math/blob/5cfe74ed7a315128e4f0c983a023a38f3218dee3/research/square_sum_center23_periodic_port_banks_local_global_20261214.md) identifies the center-23 periodic optimum. [The unrestricted matching result](https://github.com/eliottcassidy2000/math/blob/a89cb05b1c786b3641312b2cddd1f4268fc35b9d/research/square_sum_fixed_center_near_linear_conflict_matching_20261214.md) finds almost linearly many physical conflicts without controlling their residue classes. The following combines the two: every bad *specific pair*, including two roots in the same selected residue class, supports such a matching.

**Theorem.** Fix a positive integer D=2C having a prime ≡3 mod 4 to odd order, a period m, and root classes A,B mod m that contain a locally admissible solution of a²+b²−z²=D at every prime. For every ε>0 and all sufficiently large X there are Ω_(D,m,A,B,ε)(X^(1−ε)) mutually disjoint literal conflicts with both roots in [1,X], the larger in A and the smaller in B. In particular, at center 23 any periodic candidate of density above 4183/5390 requires at least that many root deletions to make its prefix independent. No independent bank at symmetric difference O(X^(1−δ)) from a fixed periodic bank of greater density exists, for any fixed δ>0. The same conclusion holds for the respective exact periodic density at center 287.

**Proof.** Use the free-sign reciprocity step of the periodic theorem. It produces a fixed positive integer u and a fixed reduced progression of primes ℓ such that U=uℓ obeys the fixed local precisions, and D is a nonzero square modulo ℓ. It also supplies a fixed congruence b≡b₀ mod Q (where Q is independent of ℓ) such that any b satisfying it and b²≡D mod ℓ gives the desired classes when one sets
```
 V=(b²−D)/U,     a=(V−U)/2,     z=(V+U)/2.
```
Indeed the congruence on b and agreed precision of U retain a,b at all primes dividing 2m; outside the finite bad prime set, integrality comes from the new root mod ℓ.

For ℓ in [T,2T], choose one such b in [Kℓ,(K+Q)ℓ), using the CRT period Qℓ. Fix K large enough that the lower bound for a, asymptotically (K²/u−u)T/2, exceeds 2(K+Q)T. The A-endpoint range is then strictly above the B-endpoint range for large T, regardless of whether A=B. Both endpoints are O(T). The [fixed-progression prime number theorem](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) gives Ω(T/log T) distinct edges: a pair determines its positive z and hence U. A b-endpoint has degree at most two for large T, since three distinct primes ≥T cannot divide the fixed nonzero b²−D=O(T²). For an a-endpoint each neighbor yields an ordered factorization
```
  (z−b)(z+b)=a²−D.
```
Both factors are positive at the constructed scale, and the pair determines b. So its degree is at most τ(a²−D)=O_η(T^η) for every η>0. Greedy matching now gives Ω_ε(T^(1−ε)), absorbing the logarithm by applying the divisor bound with η=ε/2. Taking T a sufficiently small constant times X proves the claim.

If a periodic candidate exceeds the certified optimum at center 23 or 287, [the finite-refinement criterion](https://github.com/eliottcassidy2000/math/blob/c93e74aa453486410304f3bed4396507bea69795/research/square_sum_center23_periodic_port_banks_local_global_20261214.md) finds a locally admissible pair of selected classes. At least one root of every matched edge must be deleted, independently of any additions. Choose ε<δ for the edit-distance consequence.

**Why this does not settle the full graph.** It constrains small changes around a fixed periodic candidate. It does not prevent a genuinely nonperiodic construction; the [large-prime isolation method](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) does beat the periodic density at finite cutoffs, by adding a linear number of individually certified isolated roots. The two results have different quantifiers.

**Concrete replay.** At D=46, classes a≡4, b≡3 mod 5 admit U=ℓ through ℓ≡3 mod 920: 46 is a quadratic residue since it is so modulo 3 and the real quadratic character has modulus 184. Pick b odd, b≡3 mod 5 in [20ℓ,30ℓ), with b²≡46 mod ℓ. Then a≡4 mod 5. For prime ℓ in [10000,20000] in this progression, exact fixtures (ℓ,a,b,z) are:
```
14723, 3940739, 340963, 3955462
15643, 3812779, 345733, 3828422
17483, 6946019, 493133, 6963502
```


## Refinement: a polylogarithmic edit barrier

The unrestricted [divisor-cluster argument](https://github.com/eliottcassidy2000/math/blob/55dde405207c5766612b3102fc3d6c4cde1252a0/research/square_sum_fixed_center_polylog_conflict_matching_20261214.md) sharpens the same **prescribed-pair** conclusion to Ω(X/(log X)^3). First keep one edge per b, retaining Ω(T/log T) edges. At a shared a, the factors z−b in the displayed factorization lie in a fixed-ratio interval [cT,CT]: b and z are O(T), and the chosen positive separation between the a and b ranges gives z−b≫T. Thus the degree is O(Δ(a²−D)), with the Hooley divisor-cluster function Δ. The [Nair–Tenenbaum moment](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=7) used in the unrestricted argument is taken over the full macroscopic a range, so imposing its residue class only decreases the sum. The polynomial a²−D is irreducible (D has an odd prime valuation) and has no fixed prime divisor. With t=21/10, Hölder on the number of represented a's bounds it below by Ω(T/(log T)^((2^t−1)/(t−1)+o(1))). The exponent is under 3. Choose one edge per represented a; the b's were already disjoint. This rules out even o(X/(log X)^3) repairs of a fixed periodic candidate above its periodic optimum.
