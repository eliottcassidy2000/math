# Sharp quadratic redundancy for two precommitted erasures

Over a field, impose the stronger local normalization det(I−P[J,J])=1 for all |J|≤2 on an idempotent P of rank r on n names. Set h=n−r. Then
```
n ≤ h²−h+1, equivalently r ≤ (h−1)².
```
This sharpens the ordinary quadratic fooling-set estimate for this chart. For every prime p and t≥1 it is attained at r=p^(2t), n=p^(2t)+p^t+1, by a circulant matrix over F_p. Thus **rank nine over F₃ needs exactly 13 names** in this normalized model, rather than the 26 in the odd trace-fiber construction. This is not a lower bound for arbitrary invertible (rather than determinant-one) local deletions or for integral unit signs.

## Alternating tensors force a full redundancy space at each name

Write Q=I−P=UV with VU=I_h, u_i the i-th row of U and v_i the i-th column of V. The hypotheses say u_i(v_i)=1 and u_i(v_j)u_j(v_i)=0 for i≠j. Put A_i=v_i u_i in End(F^h); these rank-one maps satisfy Tr(A_i A_j)=δ_ij. Let W be their orthogonal complement for the trace pairing, so dim W=h²−n. If B_α,C_α are dual bases of W, the flip X⊗Y↦Y⊗X is
```
Σ_i A_i⊗A_i + Σ_α B_α⊗C_α.
```
Indeed the tensor of dual bases of the full endomorphism algebra is basis-invariant; in matrix units it is the flip. Fix i and w∈ker u_i. Apply the flip to v_i⊗w−w⊗v_i and contract the first factor with u_i. The result is −w. Every A_j⊗A_j annihilates this alternating tensor because A_j has rank one; in the remaining sum u_i B_α v_i=Tr(A_iB_α)=0. Therefore w lies in Wv_i, while Wv_i is already contained in ker u_i. Thus Wv_i=ker u_i for each name, giving dim W≥h−1. This argument in fact gives the same bound for any fooling-set matrix, by normalizing its diagonal to one and using a rank factorization without assuming idempotency. At equality the map W→ker u_i is an isomorphism for each marked name.

## The recurrence construction is already a projection

Use the periodic sequence of [Friesen, Hamed, Lee and Theis, §4](https://arxiv.org/pdf/1208.2920#page=4), with h=p^t+1 and n=h(h−1)+1: f(k+h)=−f(k)−f(k+1), initial data f(0)=1 and f(1)=...=f(h−1)=0. Their recurrence lemmas give period n, rank h for the circulant Q with entries f(i−j), and f(k)f(−k)=0 off zero. To see idempotency, the length-n generating polynomial is
```
C(z) = (1−z^n)(1+z^(h−1))/(1+z^(h−1)+z^h).
```
This follows by summing the recurrence in the power series and using period n. The denominator G divides 1−z^n because 1+z^(h−1) is coprime to G. The roots of G are simple: G′=z^(h−1) in F_p. At an n-th root outside G, C=0. At ζ with G(ζ)=0, dividing derivatives gives
```
C(ζ) = −ζ^(n−h)(1+ζ^(h−1)) = ζ^n = 1,
```
since n≡1 mod p. Fourier diagonalization is valid since p∤n. Hence Q is a projection, and P=I−Q satisfies both deletion tests with determinant one. With r=(h−1)² no smaller h meets the bound. For p=2,t=1 this gives the seven-name, rank-four footprint of Paley; p=3,t=1 gives the new 13-name comparison with the [26-name odd trace-fiber model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4754da6af41c40270216d1afd5fb29718ad974fd/sources/witt-odd-trace-finite-prime-gluing-and-integral-sign-obstruction.md). It does not evade that source's obstruction to lifting the all-positive deletion residues as integral units.

## Replay and bridge

```js
function fixture(p,t){const h=p**t+1,n=h*(h-1)+1;let f=[1,...Array(h-1).fill(0)];for(let k=h;k<n;k++)f[k]=(2*p-f[k-h]-f[k-h+1])%p;for(let i=0;i<n;i++){let s=0;for(let j=0;j<n;j++)s=(s+f[j]*f[(i-j+n)%n])%p;if(s!==f[i]||i&&f[i]*f[n-i]%p!==0)throw Error('fixture');}return [p,h,n,n-h];}
for(const z of [[2,1],[2,2],[3,1],[3,2],[5,1],[7,1]]) console.log(fixture(...z));
```

This is a marked orientation constraint, not just a shared count: the tensor of dual bases detects the missing reciprocal pairs and a rank-one map erases alternating tensors. The [older Petersen frieze pair chart](https://github.com/eliottcassidy2000/math/blob/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1/05-knowledge/results/petersen_frieze_345_20261206/replay.js) similarly uses a specified pairing to transport matrix relations; neither that chart nor the [independent-rectangle cover](https://github.com/eliottcassidy2000/abstract-structures/blob/0084a032bf8d9bd5b65fedaa7cd1df037092b16a/abstract-concepts/frozen-tensor-erasure-independent-rectangles-moore-graphs.md) models this fixed-coefficient deletion. A source Lean frame has not been extracted.
