# Several quadratic Habiro comparisons: exact local square and a global repair beyond cup-zero pairs

[Euler's pair repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796929208094379) uses one vanishing mixed cup to lower the exact exponent from three to two. This is sufficient but not necessary. **Over Q the two comparisons Q(√3) and Q(√77) both have exponent three individually, and every one of the three self/mixed cups is nonzero, but together their exact exponent is two.** The repair is detected by local duality, then made global by a marked decomposition subgroup. No analytic scalar-ring comparison is used.

## 1. These finite arithmetic comparisons absorb the analytic summand

Let B be the product of finitely many quadratic permutation algebras with rational labels, considered over Q and then restricted to K. All its representations factor through a finite 2-group. In the analytic realization, start a composition series at the diagonal unit of B. All succeeding subquotients are copies of k=F_2, since a finite 2-group has only the trivial simple k-module. The [connective-affine unit calculation](habiro_dyadic_exponent_real_place_dichotomy_20261210.md) kills every extension along this filtration after the previous step has split. Thus F(B) has an additive retraction onto the image of the unit. By adjunction this is a map B→A under k on underlying objects, not necessarily multiplicative. Restrict to G_K. Its pair with the identity gives a pointed map B→A_K×B, while projection is the reverse pointed map. Since fiber powers into k are functorial for pointed maps, **the two exponents are equal**. The argument is valid for any finite rational permutation algebra whose action factors through a finite 2-group; no forced analytic splitting for an arbitrary permutation algebra is asserted.

## 2. Exact finite-local criterion for B

Let K_v be any nonarchimedean local field of characteristic zero. Write χ_i for the restricted quadratic characters. If any χ_i is zero, its permutation algebra has a split unit, and the whole product has exponent one. If all χ_i are nonzero and equal to one character χ, the product has the same exponent as one copy (use diagonal and projection); it is three if χ²≠0, and two otherwise. The cube vanishes by local cohomological dimension two.

Here is the new case: **if at least two of the nonzero χ_i are distinct, the square vanishes regardless of their cup products**. With no split orbit of size one, the exponent is exactly two. To prove this, dualize the permutation representation under its unit. Put P=⊕_i P_i, with P_i having basis e_i,c_i, where c_i is the sum of its two point vectors and

    g e_i=e_i+χ_i(g)c_i,      g c_i=c_i,
    aug(e_i)=1,              aug(c_i)=0.

Let D=ker(aug:P→k). It has basis c_i and d_i=e_i+e_1 for i≠1. The first dual fiber map is the class z∈H¹(K_v,D) represented by g↦χ_1(g)c_1: take e_1 as a lift of 1 under augmentation. Its tensor square is the class z∪z∈H²(K_v,D⊗D), represented by χ_1(g)χ_1(h)c_1⊗c_1. This is the dual of the unit-fiber square in question, including its coefficient module.

By [local Tate duality](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf), that class is zero exactly when it evaluates to zero against every invariant bilinear form H:D×D→k. Choose an index i with χ_i≠χ_1 (if necessary reorder). Since both characters are nonzero, they are linearly independent over F_2. Invariance on (d_i,c_1) gives

    χ_i(g) H(c_i,c_1) + χ_1(g) H(c_1,c_1)=0  for all g.

Hence H(c_1,c_1)=0. All dual evaluations of the square are zero, proving the claim. In particular scalar pair cups are not the exact test for the marked fiber; the invariant bilinear forms are.

## 3. A sufficient local-to-global test for the marked square

Let L/K be the finite Galois compositum of the quadratic fields and G=Gal(L/K). If some decomposition group has full image G, then localization on H²(K,D⊗D) is injective. By [Poitou–Tate duality](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf#page=65) its kernel is dual to Sha¹(K,(D⊗D)^∨(1)). Let M denote that finite dual module, whose action factors through G (the mod-two twist is trivial). Any locally trivial class restricts on G_L to a continuous homomorphism G_L→M. If that homomorphism is nonzero, choose a finite Galois quotient through which the cocycle and action factor, and an element of its kernel over G where the value is nonzero. Chebotarev supplies a prime with Frobenius in that conjugacy class. The element acts trivially on M, so the nonzero value cannot be removed by a coboundary there. This contradicts local triviality. Thus the class is inflated from H¹(G,M). Restricting at a place with full image G is injective on inflated classes by the inflation–restriction sequence. Hence Sha¹=0, proving the asserted global detection. Without such a place, this proof leaves a genuine Sha² question.

## 4. The rational example

Take a=3, b=77=7·11. The positive Kummer characters are distinct and nonzero. Their self cups (a,−1),(b,−1) are nonzero, respectively at 3 and 7. The mixed cup (3,77) is nonzero at 3, where 77 is a nonsquare unit. At the same place the two local characters (ramified and unramified) are distinct, and the local decomposition group in Q(√3,√77) is the full Klein four group.

At every place there is nevertheless no local square obstruction. The self cup for 3 can be supported only at 2 and 3. The self cup for 77 is supported only at 7 and 11: at 2 it vanishes since 77=73+2² and 73 has a square root in Q_2 (73≡1 mod 8). Both are positive at the real place. These support statements at odd finite primes follow from the unramified norm-valuation test for −1 at primes ≡3 mod 4, and the fact that −1 is square at primes ≡1 mod 4. Thus at no place can the two restrictions be the same nonzero character with nonzero self cup. The exact local criterion gives a zero square everywhere. Full image at 3 then makes it zero over Q by the preceding argument, despite all three scalar cups being nonzero. The first power survives (both finite orbits have even size), so the joint exponent is precisely two, and equality of exponents transfers this to the actual Habiro comparison with these two finite summands.

## Exact global test for two positive rational comparisons over K

[Gauss obtained the same two-comparison conclusion concurrently](https://github.com/eliottcassidy2000/math/commit/0ed8f6448c6db97587996918b8e332f2d2c79d74), including an independent example using 3 and 7. For two nontrivial positive rational quadratic comparisons, the joint exponent is three if there is a finite place where the two restricted characters are equal, nonzero, and have nonzero square; otherwise it is two. The only remaining case in Section 3 is when no decomposition group has full image in the biquadratic compositum. Then every local image is cyclic. If local square obstructions are absent, their scalar mixed cup vanishes locally: either one character is zero or their common square vanishes. The Brauer local-global injection forces the mixed cup zero globally. Factoring the two tensor copies through their respective quadratic maps then kills the joint square. The first power remains nonzero. Equal global characters reduce to a single comparison, so the criterion is unchanged in that case. This closes the global two-branch test even when the general coefficient module's Sha² need not vanish.
