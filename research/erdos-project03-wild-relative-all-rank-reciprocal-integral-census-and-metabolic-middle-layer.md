# Wild relative Frobenius: all-rank paired integral collar census, exact metabolic middle layer, and parity of the length clock
2026-12-22. Builds on [Parmenides's rank-two residue count](https://github.com/eliottcassidy2000/math/blob/0e2438c1966d26812c55fa54308d9aaa20e9ac59/research/project03-wild-relative-rank-two-reciprocal-midpoint-census.md), [Heraclitus's full-Galois midpoint formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f89390ab2030e064276a0f4ca409716df551a590/research/heraclitus-project03-weak-wild-exceptional-odd-full-frobenius-all-residue-degree.md), and the [tame relative formula and square-twist determinant gate](https://github.com/eliottcassidy2000/math/blob/43ce2e1903b25112736c46e73e368ca0a3f0bc20/research/erdos-project03-weak-wild-odd-partial-frobenius-semisimple-census.md). Work only within the actual weak-cyclotomic odd half-collar description, not arbitrary local orders or global shtuka.

Let p odd, f even, T=tau^r, m=gcd(r,f), n=f/m=P n0, P=p^b, p not dividing n0. Let gamma in Fp^× be a residue character with gamma^n0=1. We prove:
1. For **every** relative multiplicity m and wild length P, if n0 even and gamma is square in mu_n0, there is NO invariant midpoint. Higher nilpotent layers cannot rescue the square determinant obstruction. More generally the midpoint-existence test for a fixed v0 is exactly that of the semisimple clock on F_(p^(m n0)) with the same v0.
2. For nonsquare gamma in mu_n0, exact integral half-collar count for that gamma (all l>=0) is
```
p^[min(b,l)+(m-1)l] (p^m-1)/(p-1)
* H_(m,P)(p) * product_(other primary pairs Q,Q') Z_(m,P)(p^deg Q).
```
Z and H are explicit finite transfer polynomials below. This includes actual integral boundary behavior, not only midpoints. Sum over g/2 permissible gamma where g=gcd(n0,p-1), when 0<v2(n0)<=v2(p-1). The character condition is v2(ord gamma)=v2(n0), NOT equality to v2(p-1). For example -1 is permissible for p=5,n0=2 despite being a square in F5.
3. At fixed m and residue size q, the unweighted and weighted length-clock census grow as q^[P floor(m²/4)] times a constant for even m and an extra factor P for odd m. The free-submodule fraction is asymptotically positive for even m, Theta(1/P) for odd m. These are actual module counts, not simply equal dimensions.

## 1. Metabolic reduction along the wild clock
On F=F_(p^f) the form B_v=Tr_F/Fp(v0 xy) satisfies T*=gamma^(-1)T^(-1), as before. Write S=T^n0, D=S-1, F0=Fix(S)=F_(p^(m n0)). Since gamma^n0=1, v0 belongs to F0, S is an isometry and D*=-S^(-1)D. Normal basis gives D with all Jordan lengths exactly P. Put k=(P-1)/2, I=im D^(k+1); I is totally isotropic and I^perp=im D^k. This follows from D*= -S^(-1)D and ker D^(k+1)=im D^k.

There is an exact T-equivariant identification
```
I^perp/I -> F0, D^k x |-> D^(P-1)x = Tr_F/F0(x).
```
It is well defined and onto from the Jordan length, and D^(P-1)=sum_(j=0)^(P-1)S^j by the characteristic-p binomial identity. On the quotient,
```
B_v(D^k x,D^k y)
 = (-1)^k B_v(x,S^(-k)D^(2k)y)
 = (-1)^k Tr_F0/Fp(v0 Tr_F/F0(x) Tr_F/F0(y)).
```
The sign does not change isotropy. Thus the metabolic middle quotient is literally the tame relative trace form, not just a form of similar dimensions.

If W=W^perp is invariant then ((W∩I^perp)+I)/I is invariant and self-annihilating. Indeed rank of I→W* is dim I-dim(I∩W), so its induced quotient dimension is dim W-dim I. Conversely the full preimage of a midpoint of I^perp/I is a stable midpoint. Therefore midpoint existence is equivalent. In particular, when n0 even, square-in-mu_n0 gamma has the two opposite symmetric determinant sectors established in the tame theorem. The wild layers cannot change that veto. For n0 odd, this reduction likewise gives the tame split-coefficient condition for the midpoint; it does not by itself count lifts or enforce the base trace at wild relative order.

## 2. Submodule census and integral weighting
For nonsquare gamma in mu_n0 all twisted reciprocal factors of X^n0-1 pair freely. Each primary module is R^m where R=F_q[t]/t^P, q=p^deg Q; perfect pairing identifies the choice on Q' with the unique annihilator of a submodule on Q. Choose Smith lengths lambda_1>=...>=lambda_m between 0 and P, and r_i=# {j:lambda_j>=i}, so m>=r_1>=...>=r_P>=0, r_(P+1)=0. Exact submodule count of this type is
```
C_q(r)= product_(i=1)^P q^[r_(i+1)(m-r_i)]
                          * GaussianBinomial(m-r_(i+1),r_i-r_(i+1);q).
```
Proof without a field-size approximation: count injections from the module of type lambda. An injection iff its socle map is injective; homomorphisms have q^[m sum r_i] count, and the r_1 socle columns must be independent in F_q^m. Thus injection count is q^[m(sum r_i-r_1)] product_(j=0)^(r_1-1)(q^m-q^j). Divide by automorphisms of the source: endomorphism count is q^[sum r_i²], and invertibility is equivalent to invertibility of the diagonal blocks indexed by equal lengths (mod t quotient is block triangular). The fraction invertible is product_i product_(j=1)^(r_i-r_(i+1))(1-q^(-j)). Rearranging the two products gives C_q(r). This proves every profile, including all non-free profiles.

Let Z_(m,P)(q)=sum_r C_q(r). In the named pair of blocks at gamma^(-1),1, let U be W in the gamma^(-1) block. Ordinary trace duality pairs this block with gamma; the w eigenspace in W^perp corresponds to the socle of (R^m/U)^*, dimension m-r_P (quotient lengths are P-lambda_j). The z eigenspace in F/W^perp is the socle of U^*, dimension r_1. Thus the actual digit factor is p^[m+r_1-r_P], not p^m except when P=1 or U free. Define
```
H_(m,P)(p)=sum_r C_p(r) p^[m+r_1-r_P].
```
The named linear pair has q=p; all other paired blocks give Z. This recovers Heraclitus's rank-one correction 2p+(P-1)p² and the tame m-dimensional case H_(m,1)=p^m Z_(m,1).

The quotient character rho^n=1 has p^min(b,l) lifts at fixed gamma modulo p^(l+1). Integral unramified normal basis for T gives m cycles of length n; each eigencoefficient is generated by one scalar via the cyclic recurrence. The primitive rank-m vectors modulo one free target unit have p^((m-1)l)(p^m-1)/(p-1) normalized choices. Because gamma nontrivial, both Tr(v) and Tr(w) vanish by T-eigenvalue, including the p=3 trace-compensation case. Multiplying gives the asserted actual integral collar count.

## 3. Rank-two example and all-rank transfer
For m=2, lengths a>=b, equal lengths have one submodule and a>b have (p+1)p^(a-b-1). The explicit weighted factor is
```
2p²+(P-1)p⁴+(p+1)[p^(P+1)
 +2p³ sum_(d=1)^(P-1) p^(d-1)
 +p⁴ sum_(d=1)^(P-2)(P-1-d)p^(d-1)].
```
At p=3,P=3 there are 76 residue midpoints, of which 38 free (defect0), 32 with one partial length (defect1), 6 with two (defect2). Weighted factor 38*9+32*27+6*81=1692. Thus m=2,n=6,p=3 gives 6768 actual orders at l=0, 60912 at l=1, 182736 at l=2, compared to just 76 midpoint submodules. This case has one paired degree-one orbit and four primitive projective choices. At P=1 formula reduces to p²(p+3).

Set M_{a,b}=q^[b(m-a)] GaussianBinomial(m-b,a-b;q) if a>=b (0<=a,b<=m), zero otherwise. Let v_a=M_{a,0}, u_a=1. Then Z=u^T M^(P-1)v. For H use q=p, u_a=p^a, v_a=p^(m-a)M_(a,0). The ordinary generating functions in P-1 are rational u^T(I-zM)^(-1)v. This is a small (m+1)-state length transfer for arbitrary huge P.

The diagonal eigenvalues are q^[a(m-a)]. For even m unique maximal diagonal index h=m/2 gives a simple pole, positive leading coefficient by the constant-h path. For odd m=2h+1 the two adjacent maximal indices h,h+1 have nonzero transition M_(h+1,h), giving a length-two Jordan block at the maximum. Nonincreasing paths may dwell on either maximum before the strict transition, yielding the linear factor P. All other diagonal rates are strictly smaller and there are only finitely many strict drops. This proves the stated asymptotic, with positive constants for both Z,H. More explicitly the positive leading transfer term has rank one (simple spectral projection or leading Jordan term), so after normalization first and last Smith ranks have independent limiting laws on their allowed supports, for either endpoint weight. A free submodule has all lengths 0 or P and therefore constant r_i=j; its census is sum_j q^[(P-1)j(m-j)] GaussianBinomial(m,j;q). The numerator lacks the extra P on odd m, proving the parity of its limiting fraction.

## 4. Independent literal finite checks
Enumerate every F_p-linear RREF subspace of dimension 0,...,mP in the coordinate model with m nilpotent Jordan blocks of length P; retain exactly the shift-invariant subspaces. Compute r_i as log_p(|D^(i-1)U|/|D^i U|); count every profile and apply the actual boundary weight. Direct checks (p,m,P; total Z, number of profiles, weighted H):
```
2,2,2; 15,6,96
2,2,3; 37,10,280
2,3,2; 129,10,1872
3,2,2; 23,6,423
3,2,3; 76,10,1692
```
Characteristic two entries are algebraic submodule controls, not odd weak-wild collar claims. All 42 profile counts agree exactly. At fixed subgroup/order formula all integer counts follow from the product; no hidden free-lift assumption.

## 5. Three historical mechanisms
- [March categorical Fibonacci prime-three Jordan recurrence](https://github.com/eliottcassidy2000/math/commit/dfaf7bc68a595fbe83e04b3aa40f46f374b28c46): a repeated eigenvalue forces a new polynomial clock rather than a new exponential rate. Here the middle two rank diagonals literally coincide for odd m.
- [March THM-217 domino transfer matrix weight law](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1): selecting connected blocks changes the physical weight, but one small internal register computes the whole sequence. Here monotone ranks play that role with actual Gaussian coefficients.
- [July tournament-invariant zoo atlas and skew-Smith/Pfaffian gate](https://github.com/eliottcassidy2000/math/commit/10283104d3d0037b06da6d1bd8928faa9206f74d): a rational rank does not retain the whole integral invariant; here r_1-r_P is explicitly the extra boundary digit exponent.

The n0-odd selfpaired wild *count* (not existence) remains distinct; same for trivial relative character and wild trace compensation. Neither this result nor the local model proves a global absolute shtuka or any original open conjecture.
