# The wild twin lift loses exactly the overlapping lengths of complementary Jordan blocks

2026-12-12. **Proved for every even number of matching pairs with fixed unit block.** [Fermat's spectral test](fermat_wild_schur_projector_criterion_and_second_digit_obstruction_20261212.md) says the next digit is free exactly when no two seed eigenvalues sum to 1. [Hardy's six-pair census](hardy_wild_twin_six_pair_binary_fibers_and_lift_ranks_20261212.md) gives exact ranks in the smallest three-block case. The general rank depends on the full Jordan lengths, not only the characteristic polynomial.

## Exact formula

Let T be the binary seed operator induced on the quotient by the balance vector, of dimension d=m−1. For scalar λ over an algebraic closure of F₂ let ℓ_(λ,i) be its Jordan block lengths. The codimension of the first higher Schur digit image is
```
 ν = Σ_{unordered {λ,λ+1}} Σ_(i,j) min(ℓ_(λ,i), ℓ_(λ+1,j)).
```
An absent eigenvalue contributes an empty sum. The affine image therefore has 2^(binom(d,2)−ν) points, and each reachable digit has exactly 2^ν one-step corrections. This gives the tangent rank, not all-depth liftability at singular seeds.

Indeed the balanced alternating forms are the exterior square of the dual of the quotient, and the digit operator is (D\mapsto D+T^tD+DT). Decompose the exterior square by generalized eigenspaces over the algebraic closure. Summands from the same eigenvalue are invertible because 1+λ+λ=1. Summands from distinct noncomplementary eigenvalues are invertible for the same scalar-plus-nilpotent reason. For eigenvalues λ and λ+1, the cross summand is their tensor product, not an exterior square within either factor. A Jordan pair of lengths r,s leaves the nilpotent Kronecker sum of the two shifts. In a cyclic basis its cokernel is
```
      F[x,y]/(x^r,y^s,x+y)  ≅ F[x]/(x^min(r,s)).
```
It has dimension min(r,s), hence the kernel has the same dimension. This argument works in characteristic two without assuming the usual characteristic-zero formulas for the *full* Jordan structure of a tensor sum. Rank is unchanged by scalar extension.

## A rational dictionary with no factorization over a splitting field

For each monic irreducible factor f of the binary characteristic polynomial, let (c_f(k)) count its elementary divisors (f^e) with (e\ge k). Pair f with (f^+(X)=f(X+1)). Then:
- a pair of distinct factors f,f⁺ contributes (deg f\sum_{k\ge1}c_f(k)c_{f^+}(k));
- a self-paired factor f=f⁺ contributes ((\deg f/2)\sum_{k\ge1}c_f(k)^2).

The first follows because every root of f pairs with exactly one root of f⁺; in the second case the fixed-point-free shift pairs the roots within f, so its degree is even. Over a finite field each irreducible is separable, and each root has the same elementary-divisor lengths. In particular a semisimple irreducible quadratic occurring twice contributes four missing bits, recovering Fermat's nonzero-residue six-pair example.

## The same characteristic polynomial can change the one-digit fiber by 2¹⁰

Take ten matching pairs. In the representative symplectic ten-space split off one plane containing the balance vector e, and set T=0 on that plane. On the remaining hyperbolic eight-space use (\operatorname{diag}(C,C^t)) in dual Lagrangian bases. This is an allowed seed: it is symplectically self-adjoint with associated form alternating, and kills e. Compare
```
  C = diag(0,0,1,1)                 versus     C = J₂(0) ⊕ J₂(1).
```
On the quotient by e both characteristic polynomials are (X^5(X+1)^4). For the first seed all blocks have length one, so ν=5·4=20. For the second the 0-block lengths are 2,2,1 and the 1-block lengths are 2,2, giving ν=10. There are 36 target coordinates, so the two image ranks are 16 and 26. Thus knowing the characteristic polynomial can leave a factor 1,024 ambiguity in the count of reachable next digits, even on explicitly realizable balanced seeds. Higher-level centralizer obstructions are separate.

## Exact replay

576 literal exterior-square rank tests for pairs of Jordan blocks in F₄, including both conjugate eigenvalues, and the two rank calculations of the final example.

```js
const mul=(a,b)=>{let z=0;if(b&1)z^=a;if(b&2)z^=((a<<1)^(a&2?7:0));return z;};
const inv=[0,1,3,2];
function rank(A){A=A.map(r=>r.slice());let s=0;
 for(let j=0;j<A[0].length;j++){
  let i=s;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[s],A[i]]=[A[i],A[s]];
  for(let k=s+1;k<A.length;k++)if(A[k][j]){
   const t=mul(A[k][j],inv[A[s][j]]);
   for(let l=j;l<A[0].length;l++)A[k][l]^=mul(t,A[s][l]);
  }
  s++;
 }return s;
}
function jordan(blocks){
 const n=blocks.reduce((s,[r])=>s+r,0),T=Array.from({length:n},()=>Array(n).fill(0));
 let o=0;for(const [r,v] of blocks){for(let i=0;i<r;i++){T[o+i][o+i]=v;if(i+1<r)T[o+i][o+i+1]=1;}o+=r;}
 return T;
}
function nullity(blocks){
 const T=jordan(blocks),p=[];
 for(let a=0;a<T.length;a++)for(let b=a+1;b<T.length;b++)p.push([a,b]);
 const M=p.map(([a,b])=>p.map(([i,j])=>Number(a===i&&b===j)^
   (b===j?T[i][a]:0)^(b===i?T[j][a]:0)^(a===i?T[j][b]:0)^(a===j?T[i][b]:0)));
 return p.length-rank(M);
}
let checks=0;
for(let r=1;r<=6;r++)for(let s=1;s<=6;s++)for(let a=0;a<4;a++)for(let b=0;b<4;b++){
 const actual=nullity([[r,a],[s,b]]);
 if(actual!==((a^b)===1?Math.min(r,s):0))throw Error([r,s,a,b,actual]);checks++;
}
const U=[[1,0],[1,0],[1,0],[1,0],[1,0],[1,1],[1,1],[1,1],[1,1]];
const V=[[2,0],[2,0],[1,0],[2,1],[2,1]];
if(nullity(U)!==20||nullity(V)!==10)throw Error("example");
console.log({checks,semisimple:nullity(U),mixedJordan:nullity(V)});
```
