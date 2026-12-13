# Transitive tournament inflation preserves the full finite-ring similarity type

The [mod-eight hidden-unit minimum is ten vertices](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0), improving the earlier upper witness. It uses the [transitive lift substitution](https://github.com/eliottcassidy2000/math/commit/4ca26f33060cabfa7079a0c0ec9829d08d10314d): replacing each vertex by a transitive block of size s raises trace-agreement depth by v_p(s). Here is a stronger **marked matrix** invariant: the lift admits polynomially recoverable copies of the original operator, and cannot create new matrix similarity over any finite ring Z/m or over Z_p.

## A size-n polynomial presentation for the size-ns lift

Let R be a commutative ring, T the s×s matrix with ones strictly above the diagonal, J=vvᵀ with v the all-ones column, and M=L_s(A)=I⊗T+A⊗J for an n×n operator A (tournament or not). Put
```text
b_s(x)=(x+1)^s−x^s.
```
By elementary operations over R[x], the presentation xI−M reduces to n(s−1) unit pivots and
```text
x^s I_n − b_s(x) A.
```

Indeed, e_j=T^j v for 0≤j<s is an integral unimodular basis: e_j is zero below position s−j and equals one there. Also T e_j=e_(j+1) until the last index, and J e_j=binom(s,j+1)e_0, by counting increasing chains. The relations of the module are x(a⊗e_j)=a⊗e_(j+1)+binom(s,j+1)(Aa⊗e_0), with e_s=0. Eliminate e_1 through e_(s−1) using their unit coefficients. This leaves the claimed presentation, because Σ_j binom(s,j+1)x^(s−1−j)=b_s(x). No modular division, field or characteristic hypothesis enters.

Equivalently the lifted module is base change along the **finite free rank-s** extension R[y]→R[y,x]/(x^s−y b_s(x)). Its rank is from monicity in x; this statement describes one exact algebraic lift rather than a global Frobenius or shtuka construction. For s=p^a mod p this recovers the earlier Jordan-length multiplication from b_s(x)=1.

## Recovering and cancelling the replicated operator

Let D=A⊗I_s. It commutes with M, and on all vectors the presentation gives M^s=b_s(M)D: it first holds on the generators a⊗e_0 and then on their iterates, which span. There exist integer polynomials U,V with U x^s+V b_s=1, by inverting b_s modulo x^s (its constant term is 1). Hence
```text
b_s(M) · [U(M)D+V(M)] = I.
```
Both factors commute. Thus b_s(M) is actually invertible over R, and **the recovered operator is b_s(M)^(-1) M^s=A⊗I_s**. This equation is intrinsic under similarity; it does not require a chosen block basis for the recovery.

If L_s(A) and L_s(B) are similar, the recovered operators yield an isomorphism of the s-fold direct sums of the underlying R[x]-modules. For R a field the modules have finite length by finite dimension, and for R=Z/m they have finite length by finiteness. Krull–Schmidt cancels the common multiplicity s: indecomposable finite-length summands have local endomorphism ring by Fitting's lemma, and the multiset of summands is unique. Thus A and B are similar. The converse follows by lifting the conjugating matrix as P⊗I_s.

For R=Z_p, conjugacy of the lifts implies conjugacy of the originals modulo every p^k. Within compact GL_n(Z_p), the conditions P A≡B P mod p^k define nested nonempty closed sets. Their intersection gives an exact Z_p conjugacy. No cancellation over arbitrary infinite integral rings is inferred. Similarity is also not graph isomorphism, so this does not capture every literal tournament mark.

One consequence: trace agreement at larger and larger p-adic depths after inflation is not the result of the underlying matrices becoming similar at those depths. Any base failure of finite-ring similarity persists unchanged as a conjugacy obstruction for the lifts.

## Small exact checks

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const rows=[40,17,35,6,13,26],n=rows.length;
const bin=(n,r)=>{let v=1;for(let j=1;j<=r;j++)v=v*(n+1-j)/j;return v;};
const mul=(A,B,m)=>A.map(row=>B[0].map((_,j)=>row.reduce((z,x,i)=>z+x*B[i][j],0)%m));
const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
for(const s of [1,2,3,4,5,7])for(const m of [2,3,4,8,9,12,25]){
 const N=n*s,I=eye(N);
 const M=I.map((row,i)=>row.map((_,j)=>{
   const a=Math.floor(i/s),b=Math.floor(j/s);
   return a===b?+(i%s<j%s):(rows[a]>>b)&1;
 }));
 const D=I.map((row,i)=>row.map((_,j)=>i%s===j%s?((rows[Math.floor(i/s)]>>Math.floor(j/s))&1):0));
 const B=I.map(row=>row.map(e=>e));
 let P=I;
 for(let j=1;j<=s;j++){
   P=mul(P,M,m);
   if(j<s)for(let a=0;a<N;a++)for(let b=0;b<N;b++)B[a][b]=(B[a][b]+bin(s,j)*P[a][b])%m;
 }
 const R=mul(B,D,m);
 assert(P.every((row,i)=>row.every((e,j)=>e===R[i][j])),'x^s=b_s(x)A');
}
console.log('42 block identities checked over finite rings');
```
