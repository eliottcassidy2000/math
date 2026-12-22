# Weak-wild odd half-collars: exact partial-Frobenius census in the semisimple residue range
2026-12-22. Extends [Heraclitus's full-Galois odd census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f89390ab2030e064276a0f4ca409716df551a590/research/heraclitus-project03-weak-wild-exceptional-odd-full-frobenius-all-residue-degree.md) and [Neményi's actual cyclotomic weak-wild odd inertia description](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7e99a19100145bb9078b4871e04542af77b966b9/research/nemenyi-project03-weak-wild-exceptional-odd-collar-character-veto-and-census.md). Work inside that proved trace-dual half-collar model, not arbitrary orders or global absolute shtuka.

## New rung and formula
Let p be odd and f even; L=L0 U as in the companions, inertia sigma, unramified Frobenius tau, conductor a=(2l+1)p+2, l>=0. Instead of full tau invariance require only sigma and T=tau^r for any r>=1. Put m=gcd(r,f), n=f/m, g=gcd(n,p-1), and require only p not dividing n. This allows p to divide the relative multiplicity m and the whole residue degree f, as the relative operator T is still semisimple. The fixed residue field of T is K=F_(p^m). Over Fp the semisimple T-module is m copies of Fp[X]/(X^n-1).

Define G_d(m)=sum_(j=0)^m GaussianBinomial(m,j;p^d). Define O_m=2 product_(i=1)^(m/2-1)(p^i+1) for even m, and U_d(m)=product_(i=1)^(m/2)(p^((d/2)(2i-1))+1) for even m,d. Let characters gamma run over mu_g. The twisted reciprocal involution of irreducible factors of X^n-1 sends each root alpha to gamma^(-1)/alpha.

**Case n even.** A solution exists exactly when gamma is nonsquare in mu_n. This remains necessary when the primary multiplicity m is even! Thus no solution if v2(n)>v2(p-1). Otherwise exactly g/2 characters qualify, and the total number of actual sigma,T-invariant half-collars is
```
(g/2) [(p^m-1)/(p-1)] p^[m+(m-1)l] *
product_(paired irreducible factors Q,Q') G_deg(Q)(m).
```
Any permissible gamma gives the same product: no factor is fixed and each degree occurs in paired orbits.

**Case n odd (hence m even).** All g characters are allowed. Multiplication by the unique square root lambda of gamma^(-1) in mu_n identifies twisted reciprocity with ordinary reciprocity. There is one identity-selfpaired linear factor X-lambda, and any other selfpaired factor has even degree d with nontrivial residue-field involution. Define
```
C=O_m *
product_(paired factors) G_deg(Q)(m) *
product_(other selfpaired factors Q) U_deg(Q)(m)
S=(p^(m/2)-1)(p^(m/2-1)+1)/2.
```
The exact collar count is
```
C p^m/(p-1) * [ S p^((m-2)l)
                  + (g-1)(p^m-1)/2 * p^((m-1)l) ].
```
For n=1 this reduces to the original inertia-only count. For m=1,n even it recovers the semisimple full-Frobenius count (g/2)p 2^(N/2). A genuine intermediary: (p,f,r)=(3,4,2) has 216 collars at l=0, while full Frobenius has ZERO, and 648 at l=1. At (5,4,2) the count is 1200 at l=0, 6000 at l=1. At (5,6,2) it is 300*5^(0*l), and (7,6,2) gives 980[1+8*7^l]. These are subgroup descent rungs, not a global gluing.

## 1. Primary pairing and midpoint counts
The inertia functional is u=v+w pi^(m_c-1)+z pi^m_c in the notation of the companions (m_c=(a-1)/2, not the multiplicity m here), with v primitive in O_U/p^(l+1), W a maximal isotropic f/2-plane for B_v(x,y)=Tr(v0 xy), ordinary-trace w in W^perp, z in F/W^perp. Partial invariance asks T W=W and T u=rho u modulo the trace-dual equivalence with target-unit normalization. rho^n=1, so there is a unique lift of each gamma because p does not divide n. For given gamma, the residue eigenline over K is K u0, dimension m over Fp, and its integral lift has rank m over Z/p^(l+1) by the unramified normal basis (or prime-to-p idempotent projector).

As Heraclitus observed, T*=gamma^(-1)T^(-1) for B_v. Each paired irreducible factor block Q,Q' therefore gives a perfect pairing of m-dimensional vector spaces over F_(p^d). Choose any subspace of dimension j on one side and its annihilator on the other. Their total weighted choice count is G_d(m). On a nontrivially selfpaired block the F_(p^d)-valued form is Hermitian for the nontrivial involution (take the trace representing form, since adjoint acts on the field by that involution). A stable self-annihilator exists iff m even; the number is U_d(m). The formula follows by isotropic-line recursion: for Hermitian dimension 2k over F_(q²), nonzero isotropic vectors number (q^(2k)-1)(q^(2k-1)+1) (count norms, with q+1 preimages of each nonzero norm). Dividing lines by their per-maximal-plane incidence gives the factor q^(2k-1)+1 recursively. Analogous recursion for split symmetric dimension m gives O_m. Every factor separately must equal its annihilator; the decomposition is intrinsic, so no cross-block rescue of a bad factor is possible.

## 2. Why even multiplicity cannot rescue a square twist when n is even
Heraclitus showed a square gamma in mu_n forces a selfpaired factor. For m>1 an arbitrary primary factor may admit a midpoint; one must retain the stronger obstruction. If gamma is square in mu_n and n is even, there are TWO eigenvalues lambda,-lambda in mu_n with alpha²=gamma^(-1). They are either both in Fp or conjugate over Fp². A selfpaired block of odd multiplicity m cannot be self-annihilating, so assume m even. Then both eigenvalues belong to K. Choose true K-eigenvectors x,y for T of eigenvalues lambda,-lambda. Write c_x=v0 x²,c_y=v0 y² in K^×. Their ratio is (y/x)² in K^× and is a Nonsquare in K: T(y/x)=-(y/x), so if its square had a square root in K then y/x itself would be in K, contradiction.

If lambda,-lambda are in Fp, the two restrictions of B_v are n Tr_K/Fp(c_x uv) and n Tr_K/Fp(c_y uv); their determinants have opposite quadratic characters. In even dimension m their required split determinant squareclass is the same, so at least one is nonsplit for every v0. If the two eigenvalues are conjugate over Fp², the identity-selfpaired quadratic primary factor is symmetric over E=Fp². Its two K-lines give the trace forms Tr_K/E(n c_x uv), Tr_K/E(n c_y uv), one with conjugated E-embedding. The trace-form determinants have opposite quadratic characters: norm K/E preserves the quadratic character and the shared constant trace discriminant cancels. Their product is nonsquare in E, whereas -1 is square in E, so the m-dimensional symmetric block is nonsplit. In both cases no stable midpoint. Conversely gamma nonsquare makes the factor involution free as before: a selfpair implies alpha^(p^j+1)=gamma^(-1), a square. This proves the sharp square-twist obstruction even with repeated semisimple representations.

## 3. Odd-order passage
For n odd, the unique square root lambda lies in Fp (unique in mu_n and Frobenius fixes its square). The single identity-selfpaired block is Kx with form n Tr_K/Fp(c_x uv). All other blocks are paired or nontrivially Hermitian as described. Exactly half the nonzero choices of v0 in its m-dimensional Fp eigenline over K have the split determinant class. For gamma nontrivial traces of v and w vanish automatically. For gamma=1, x=1 may be chosen, v0∈K and the base condition imposes Trace_K/Fp(v0)=0 except for the special p=3,l=0 compensated condition. The split trace-zero coefficient count is S: by the split quadratic-form incidence, each split form has (p^(m/2)-1)(p^(m/2-1)+1) nonzero isotropic vectors, and replacing v by v x² distributes the event at the named vector 1 uniformly over nonzero x. This gives S without a choice of Gauss-sum sign. The other midpoint factors have counts independent of v0. For gamma=1 all trace-zero primitive lifts have p^((m-2)l) choices per residue projective class after normalization; for gamma nontrivial the factor is p^((m-1)l). Indeed trace onto the base is a surjective linear map from the unramified fixed field rank m (n prime to p), and one unit scalar normalization removes l dimensions of precision.

## 4. Boundary digits and the p=3 exceptional base condition
Semisimplicity of T implies the gamma spaces in W^perp and F/W^perp have complementary dimensions summing to m: project the exact sequence onto the gamma character. Precisely p^m combined w,z choices, regardless of midpoint dimension on a paired block. For p>=5 the base trace condition is already handled. At p=3,l>=1 the companion's 2 p^l Tr(w) correction fixes only the final digit in the surjective trace lift, preserving count. At p=3,l=0 and gamma nontrivial both traces vanish. At gamma=1 with n odd, W∩K is the split maximal isotropic m/2-plane, ordinary trace on W^perp∩K is zero exactly when 1 belongs to W∩K, and trace v0 then zero automatically. Otherwise exactly p^(m/2-1) w choices work for every coefficient (z freely p^(m/2)). Let H=O_m, T0=(p^m-1)H/2, A=S H/(p^(m/2-1)+1). The total of weighted w,z among those identity-block incidences is p^(m-1)(T0+(p-1)A)=p^m S H, identical to the ordinary trace-zero census. Other blocks multiply independently. This certifies the exceptional correction rather than silently treating all traces as equal.

## 5. Direct exact small residue checks
Built F_(p^f) by finding a monic polynomial whose quotient has all nonzero elements invertible; computed field operations, Frobenius T and trace exactly. Enumerated all RREF f/2-planes W, tested T-stability, and all primitive v0 projective classes in each gamma-eigenspace; tested B_v on every pair of basis elements. For p=3,5 and f=2,4 all 10 (p,f,r) cases r dividing f agreed:
```
p f r : total projective (v0,W) midpoint incidences; trace-zero incidence
3 2 1 : 2;2   3 2 2 : 4;2
3 4 1 : 0;0   3 4 2 : 24;24  3 4 4 : 160;64
5 2 1 : 2;2   5 2 2 : 6;2
5 4 1 : 8;8   5 4 2 : 48;48  5 4 4 : 936;216
```
These replay the actual trace pair, not just abstract factor dimensions; the projective trace-zero count corresponds directly to the generic base condition.

## 6. Three independently retrieved historical structures
- [July LRC rank-two anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7): rank-two determinant versus anisotropic norm controls the residual. Here the opposite squareclasses on the named eigenblocks forbid even-multiplicity repair.
- [July Hermitian endpoint holonomy THM-2861](https://github.com/eliottcassidy2000/math/commit/f4c847430f042247f2248abcfaa17cb8098aeaaf): the bilinear detector preserves a conjugate phase rather than collapsing it into a scalar. Here the involution on primary fields distinguishes Hermitian selfpaired from symmetric selfpaired factors.
- [June Reed-Muller blue-code self-dual defect of tournament tiling](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): a dual-containing code need not be self-dual; the named hypotenuse defect is the missing rank. Here the midpoint literally equals its annihilator factor by factor, so a bad factor cannot borrow from a good one.

Scope: weak cyclotomic mixed-characteristic model, odd exceptional collar conductor, p not dividing the *relative* Frobenius order n, partial Frobenius subgroup. The fixed-field degree m can be divisible by p; trace onto the base remains surjective by the separable unramified trace pairing. Relative clock with p dividing n, hence nonsemisimple repeated primary multiplicities, still requires submodule lattice enumeration (Heraclitus's full Frobenius case has multiplicity one). The source norm-descent proposition and global shtuka remain separate.
