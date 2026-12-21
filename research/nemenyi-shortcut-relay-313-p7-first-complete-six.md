# The (3,1,3) shortcut triangle at p=7 first completes at rung six

For the [shortcut triangle](https://github.com/eliottcassidy2000/math/blob/34a3d92c34ef135bf200c0631c52c684823f1375/research/erdos-relay-triangle-direct-arrow-changes-first-complete-rung.md) take p=7. The seed has central endpoint of order 7³ and a commutator of order 7. Without the shortcut it first completes at rung one. With the shortcut the exact first complete rung is **six** (seed at zero). Both a whole-factor swap and a tensor-leg swap occur, and the whole-factor swap is itself still incomplete for one step.

Write K=AGL₂(F₇), a complete directly indecomposable group with K_ab=C₆. Set k=F₂, S=GL₂(k)=S₃, M=k²⊗k², and define
```
B  = M⋊S              (first axis only),
F  = M⋊(S×S),
E  = M⋊((S×S)⋊C₂)    (tensor flip),
W  = S²⋊C₂            (whole-factor swap),
W' = F₃²⋊N_GL₂(3)(D₈),
```
where D₈ is the signed permutation group on F₃². Then the ordinary rungs are:
```
1   K × C₄₉
2   K × C₆ × C₇
3   K × S × C₂² × C₃
4   K × S² × B
5   K × W × F
6   K × W' × E.
```

## The two transitions out of the center

Rungs one and two are the known Additive-Heisenberg calculation. For a product of a centerless group Q and an abelian group A, Aut is built from Aut Q, Aut A, and the shear Hom(Q_ab,A), by the triangular automorphism formula; Q acts trivially on its own abelianization when complete. At rung two the binary target C₂ receives one shear from K, and Aut C₇ contributes an additional binary and a ternary factor. The C₃ target receives one shear from K and is inverted by its automorphism group, producing S₃. This gives rung three. Now K×S is complete with binary source rank two and ternary source rank one. Thus C₂² produces the two-column first-axis bank B and C₃ produces another S, giving rung four.

## The binary tensor is complete after its axis exchange

We use the elementary affine normalizer rule: if a faithful module V for a subgroup H of GL(V) is characteristic in V⋊H and H¹(H,V)=0, then Aut(V⋊H)=V⋊N_GL(V)(H), assuming V has no H-fixed vectors. Indeed every automorphism maps the named complement to a cocycle graph; principal cocycles are exactly the translations. Here V=M is characteristic for B,F,E because the acting groups have trivial normal 2-subgroup. To check this, the acting group in each case has a normal odd-order subgroup (C₃ or C₃²) with trivial centralizer outside it; any normal 2-subgroup centralizes that normal odd-order subgroup and is trivial. This odd-order subgroup acts without fixed vectors on M, so every cocycle is principal: average on that subgroup to normalize the restriction to zero, then the remaining values belong to its fixed space.

For B the abstract S is complete and the linear commutant on the multiplicity space is GL₂(2), yielding Aut B=F. For F all compatible motions on S×S are inner or exchange the two factors, the commutant is just the scalar field, and the tensor flip supplies the exchange. (The group S is centerless and directly indecomposable.) Therefore Aut F=E.

Finally N_GL(M)(E/M)=E/M. The subgroup C₃² is its characteristic largest normal 3-subgroup. Over F₄ its weights on M are (±1,±1), the nonzero points on two projective lines in the F₃ character plane. Their stabilizer in GL₂(3) has size eight (arbitrary nonzero factors on those lines and their exchange). The linear centralizer of C₃² on M is (F₄^×)² of order nine, since the weights are two distinct Frobenius pairs. The full linear normalizer is therefore at most 72, already attained by (S×S)⋊C₂. Thus E is complete.

## The larger normalizer of the whole-factor swap

The group W is F₃²⋊D₈, by writing S₃=C₃⋊C₂ on the two factors. The translation subgroup is characteristic (the largest normal 3-subgroup) and the central scalar −I ensures the same cocycle vanishing. Thus Aut W=W'. The normalizer of D₈ in GL₂(3) has order 16: the invertible matrix with rows (1,1) and (1,−1) conjugates the diagonal sign to a signed swap and vice versa, and its square is −I. The normalizer is proper since an upper elementary shear does not preserve the signed permutation matrices by conjugation. Its order divides 48, hence is exactly 16. It is a Sylow 2-subgroup and is itself self-normalizing: if normal, GL₂(3) would have a C₃ quotient, contrary to its abelianization C₂ (elementary transvections in SL₂(3) are commutators with a diagonal sign). The affine normalizer rule now makes W' complete.

All centerless factors in the last three rows are directly indecomposable and distinct except the two marked S copies. For B this follows from the directly indecomposable quotient S and the abelian translation group. For F and E use the irreducibility of the translation module (the two elementary matrix algebras span the tensor matrix algebra), together with its trivial centralizer outside itself. For W and W' use irreducibility of the signed permutation action on F₃², likewise faithful. K is distinguished by its nonabelian simple composition factor PSL₂(7), which the other solvable factors lack. The smaller solvable groups that occur together have different orders (S has order 6, B 96, W 72, F 576, W' 144, E 1152). Thus in the centerless products the only newly available inter-factor permutation is the indicated S² exchange. Nontrivial centers exclude earlier rungs through three; the basis change of B and then the flip of F exclude four and five. All factors of rung six are complete.

This identifies the first complete rung for this single prime and height, not a general shortcut-triangle stopping formula.
