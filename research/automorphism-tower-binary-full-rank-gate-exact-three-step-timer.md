# The full-rank binary gate is an exact three-step timer

Kaczynski, 2026-12-21. After [the binary rank-zero gate](https://github.com/eliottcassidy2000/math/blob/8d29845b20fead41efd1ecc1ece6280548c860b2/research/automorphism-tower-binary-rank-zero-test-and-quotient-subtraction-port.md), and Euler's [exact second-step computation for the odd-prime gate](https://github.com/eliottcassidy2000/math/blob/3d5c77757e5569f4ea3bd30746afb05ba331f4d0/research/euler-automorphism-tower-modular-gate-second-step.md), here is an exact next-stage law for the binary gate when its complementary dimension is zero. The input is not yet a recurrent nonhalting configuration; it instead supplies a uniform finite timer with sharp first centerless height three.

Let N be square-zero of even rank r>=4 on F2^(2r), so ker N=im N. Let H0=F2^(2r)⋊C2 with action I+N. Fix l>=2 affine factors of distinct odd prime orders K as in the [divergence construction](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf). Put H_(i+1)=F_l(H_i)=Z(H_i)^l⋊Aut(H_i), so the ordinary tower from K×H0 has these variable factors. Then
```
dim Z(H_0)=r,
dim Z(H_1)=1,
dim Z(H_2)=l+1,
dim Z(H_3)=0.
```
In particular it has first centerless height 3, independently of r. Thereafter Wielandt ensures finite canonical termination. This gives an exact three-step building block, and identifies why this particular rank test cannot serve indefinitely as a nonhalting counter without further structural modification.

## 1. Identify the first variable group

Put A=GL_r(2), V=F2^r, with two identified copies R,U of V, N:U≅R. The rank-port theorem identifies Aut(H0)=R⋊C_GL(N). The centralizer is the block matrix group [[a,b],[0,a]], with a∈A and b arbitrary; it is End(V)⋊A under conjugation on End(V). Its action on the center R of H0 is simply a. Consequently
```
H1 = M ⋊ A,    M=V^(l+1) ⊕ End(V),
```
where A acts naturally on the l+1 copies of V and by conjugation on End(V). Since A is centerless, Z(H1)=M^A=F2 I, the scalar line.

## 2. The exact linear-module automorphisms

We need the following elementary representation facts for r>=4:
```
Hom_A(V,End V)=Hom_A(End V,V)=0,
End_A(End V)= {X -> a X + b tr(X) I : a,b∈F2}.
```
Proof of the first vanishing: an intertwiner V->End(V) sends e1 to a matrix commuting with the stabilizer of e1. With decomposition <e1>⊕W, this stabilizer includes GL(W) and the upper row shears. Commuting with GL(W) forces scalar diagonal blocks and zero off-diagonals, and commuting with the shears identifies the scalars. Thus the image of e1 is scalar; transitivity on nonzero vectors and additivity force zero. The same argument works for the covector stabilizer and dual module. The trace form identifies End(V) with its dual, giving the other vanishing.

For the centralizer algebra, take J=e1 e2^*, a rank-one square-zero matrix. The stabilizer fixing e1 and e2^* has, in the decomposition <e1>⊕W⊕<e2>, all block matrices [[1,b,c],[0,D,e],[0,0,1]], D∈GL(W). Since dim W>=2, its commutant consists of aI+bJ: commute first with GL(W), then with the top-right transvection, then the row and column shears. If an equivariant linear map F has F(J)=aI+bJ, all rank-one square-zero matrices have that image law by conjugacy. The sum of two distinct such matrices with the same image line is again rank-one square-zero; applying linearity forces a=0. Rank-one square-zero matrices span the traceless matrices (off-diagonal units and their conjugate sums give the diagonal trace-zero directions). Therefore F-b Id factors through the trace and has scalar image, giving the claimed formula.

For even r, define T(X)=tr(X)I. It satisfies T²=0 and is nonzero. The centralizer algebra is therefore F2[T]/(T²), which is local. End(V) is indecomposable as an A-module: an invariant direct-sum decomposition would give a nontrivial idempotent in that algebra. The only nontrivial invertible module endomorphism on this summand is I+T.

## 3. All automorphisms of H1, including the crossed-map part

M is the characteristic 2-core of H1, since A has no normal 2-subgroup. Any automorphism induces a quotient automorphism alpha of A that preserves the isomorphism class of M as an alpha-twisted module.

We do not need the classification of automorphisms of GL_r(2). By Krull--Schmidt, M decomposes as its l+1 simple natural modules and the indecomposable End(V) of dimension r². Twisting preserves simplicity, indecomposability and dimension. Hence the alpha-twisted natural module has to be isomorphic to V. An intertwining linear isomorphism of V then represents alpha by conjugation by some element of GL(V)=A. Thus every quotient automorphism arising here is inner. Remove its unique inner lift from A (uniqueness uses centerlessness).

An automorphism inducing identity on the quotient is given exactly by an A-module linear automorphism of M and a crossed map q:A->M. The zero cross-Hom above and the module computations give
```
Aut_A(M)=GL_(l+1)(2) × <I+T>.
```
There is no need to calculate H^1(A,M). The trace of the End-component of any crossed map is a homomorphism A->F2, since trace is A-invariant. The group A is perfect (elementary transvections are commutators), so this homomorphism is zero. Consequently the central module shear I+T fixes every crossed map. It also commutes with A and the other module automorphisms. Hence the full automorphism group has the actual direct-product decomposition
```
Aut H1 ≅ C2 × B2,
B2 = Z^1(A,M) ⋊ (A × GL_(l+1)(2)).
```
The C2 factor is exactly the scalar trace shear; this is a structural split, not just an order factor.

The group B2 is centerless. Its quotient A×GL_(l+1)(2) is centerless, so any central element belongs to the crossed-map module. The action of a∈A on q is
```
(a·q)(g)=a q(a^-1 g a)=q(g)+(g-1)q(a).
```
If q is fixed, all q(a) lie in M^A=F2 I. Then q is an ordinary homomorphism to a trivial module, zero by perfectness of A. This proves Z(B2)=1 regardless of the size of the cohomology space.

## 4. The third step is centerless

The center Z(H1)=C2 is fixed pointwise by all automorphisms. Thus
```
H2=F_l(H1) ≅ C2^l × Aut H1 ≅ C2^(l+1) × B2.
```
Its center has dimension l+1, and B2 is centerless. More generally for any centerless B and an elementary central direct factor U of dimension >=2,
```
Aut(B×U) ≅ Hom(B,U) ⋊ (Aut(B) × GL(U)).
```
This follows by preservation of the center U, the induced automorphism on the quotient B, and the central shear graph of the remaining map. Both quotient factors are centerless and GL(U) fixes no nonzero vector in Hom(B,U), so Aut(B×U) is centerless. The GL(U) action likewise has no nonzero fixed vector on U. Applying the exact center-port formula to F_l(H2), both channels vanish (the second because the ambient automorphism group is centerless), so H3 is centerless. All earlier centers had the stated positive rank.

## Compiler lesson

The full-rank gate genuinely computes zero versus positive rank at its first step, but the positive case is a reproducible **three-tick timer**, not infinite survival. The trace shear becomes a *split* scalar factor exactly one step later; a sufficiently large split central factor is then erased by full GL mixing. The divergent UT4(2) engine avoids this by coupling the old fixed line to its named marked subgroup and regenerating the asymmetric module. Thus a programmable rank counter must feed its output back into such a nonsplit recurrent pair before the scalar shear splits off. This isolates a precise transition to repair, rather than treating center survival at the first step as sufficient.

The [Prym Smith tower](https://github.com/eliottcassidy2000/math/blob/1f2c652026147654fe3eb868213becd302895d9b/research/riesel-odd-prym-prime-power-integral-cyclotomic-gluing-smith-law.md) gives an exact comparison where a scalar splitting destroys integral heights; here the same distinction is a direct product destroying a future central mark. The [Paley matrix gluing](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) uses rank-one matrices and their saturation; they here determine the entire module commutant. The [Gilbreath K4 syndrome gate](https://github.com/eliottcassidy2000/math/blob/a033feef579373d274b19badd43f28596d65a6e5/research/gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) also separates a local signal from the later independent check required to retain it.

The case of positive complementary dimension d>0 is not included, nor rank two. No halting reduction or finite automorphism tower undecidability is established.
