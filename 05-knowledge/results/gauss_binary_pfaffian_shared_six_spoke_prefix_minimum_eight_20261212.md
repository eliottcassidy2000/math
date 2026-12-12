# Six charts for the top read, eight for the shared six-spoke prefix bank

[Littlewood](littlewood_binary_six_spoke_mixed_pfaffian_six_charts_20261212.md) gets the six-spoke volume read with six physical binary charts. Suppose **one bank of full-width charts** must supply the pure two-, four-, and six-spoke prefix reads, each by its own fixed XOR of that same bank. Then the exact minimum is **eight charts**. Even just the pure four- and six-spoke reads already force eight. The lower bound allows arbitrary overlaps of the report subsets; it does not require nested index sets. It does not count a physical chart truncated to a different set of vertices as the same report.

Use [Hadamard's bivector dictionary](https://github.com/eliottcassidy2000/math/commit/665508c5df99daddeca0fb7bbaed4d3706c95f10). For a bivector b write E(b)=exp∧(b) for the even part of its chart. The identities E(a+b)=E(a)E(b) and E(a)^2=1 are in characteristic two. A physical bank that works universally must reproduce the necessary even exterior coefficients, by Littlewood's matching coefficient extraction.

## The decomposable four-read lemma

In six dimensions over F₂, put X(a)=E(a)+1. If a∧b is zero or a decomposable four-vector, then **X(a)X(b) has zero degree-six term**. Here “decomposable” means a wedge of four vectors, not an arbitrary sum of such wedges.

* Rank two: set a=e₁∧e₂. The projected b on the remaining four dimensions has rank at most two because its product with a is decomposable or zero. Its Pfaffian therefore vanishes. Since X(a)=a, no degree-six term remains.
* Rank four: write the whole space as the support W of a plus an exterior two-space. If the outside-pair coefficient of b is one, the part of a∧b using both outside directions has coefficient a of rank four on W. The corresponding part of a decomposable four-vector would have a decomposable coefficient on W (or be zero). Therefore that coefficient of b is zero. The two mixed columns of b must now be dependent: a decomposable four-space with no both-outside coefficient projects with rank at most one to the outside two-space, and wedging by a from W to Λ³W is injective. The candidate a^[2]∧b vanishes because b has no outside-pair term, and a∧b^[2] vanishes because the mixed columns are dependent.
* Rank six: in a symplectic basis a=e₁₂+e₃₄+e₅₆. The kernel of wedging by a on bivectors is span(a), as cross-pair coefficients vanish on testing the unused pair, and the three within-pair coefficients must agree. If C=a∧b is nonzero and decomposable then a∧C=0, since a∧a=0. The two-dimensional annihilator of C's support is isotropic for the symplectic form on the dual. Extend an isotropic basis to a symplectic basis to put C in the form e₁₃₅₆ with a unchanged. Then b may be taken as e₁₃, which gives X(a)X(b)=e₁₃₅₆ exactly. The only other choice differs by a and gives the same product because X(a)E(a)=X(a). When C=0 the kernel formula gives zero. Rank zero is immediate.

## Why seven shared reports cannot work

Let S select the pure six-read, and T select the pure four-read. Both selections are even in size, since each E(b) has constant coefficient one. Any nonzero read with zero degree-two coefficient requires at least four reports: a two-report cancellation there makes the bivectors equal. By the lemma with a∧b=0, a nonzero pure six-read requires at least six, because translating a four-report selection with zero degree-two coefficient makes its bivectors 0,a,b,a+b, whose sum of exponentials is X(a)X(b).

If the bank has at most seven reports, S must have size six. Both T and S△T have decomposable degree-four coefficient and must have even size at least four. Neither can have size six, because its difference from S would then have size at most two. Thus both are size four and share exactly one chart, using all seven indices. Translate every bivector by that shared chart's bivector b₀. This multiplies outputs by E(b₀), preserving their common decomposable degree-four coefficient and their difference in degree six. Each four-report group now includes zero and has zero bivector sum, so it is of the form 0,a,b,a+b. The lemma says both translated degree-six coefficients vanish, contradicting their difference being the nonzero volume.

For the upper bound, take the eight bivectors which are sums of subsets of e₁₂, e₃₄, e₅₆. XOR over the first 1-, 2-, or 3-dimensional faces (remaining selectors zero) gives the corresponding pure prefix. Lift each bivector with the same degree-one mark e₁ by Hadamard's physical lift. Its odd part is e₁ times its even part. For each requested prefix this product vanishes, so the full exterior word is reproduced.

## A wider-bank consequence

In any ambient width, a four-report sum with degrees zero, two, and four absent is identically zero. After translation it is X(a)X(b) with a∧b=0. The rank argument above for zero covers all ranks: at rank at least six the same unused-pair test gives b in span(a); at rank four b stays in the four-space; at rank two every term of b meets the support pair, so its positive exterior terms vanish against that pair. Thus if a bank restores r prefixes, the chosen coefficient vectors for just the r−2 prefixes of degree at least six span a binary code of dimension r−2 and distance at least six. Independence follows from distinct nonzero output grades. The usual residual-code bound gives length at least sum_(i=0)^(r−3) ceil(6/2^i): puncture the support of a minimum word and take the lighter representative in each coset. In particular, any common bank for degrees 2,4,6,8 takes **at least nine reports**. This does not give a nine-report construction or a lower bound of nine for the top read alone.

## Replay

The first check tests each canonical a against all 32,768 bivectors b, using dual rank ≤2 to recognize a zero or decomposable four-vector in six dimensions. The second checks the seven-report support classification.

```js

const n=6, V=1<<n, full=V-1, E=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push((1<<i)|(1<<j));
const pc=x=>{let s=0;while(x){s++;x&=x-1;}return s;};
function image(A,b){
 const B=E.filter((_,i)=>b>>i&1),v=new Uint8Array(V);
 for(const a of A)for(const c of B)if(!(a&c))v[a|c]^=1;
 let u=0;for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(!(B[i]&B[j]))
  for(const a of A)if(!(a&(B[i]|B[j]))&&(a|B[i]|B[j])===full)u^=1;
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
  for(const c of B)if(!((A[i]|A[j])&c)&&(A[i]|A[j]|c)===full)u^=1;
 return [v,u];
}
function dualrank(v){
 const r=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(v[full^((1<<i)|(1<<j))]){r[i]|=1<<j;r[j]|=1<<i;}
 let k=0;
 for(let j=0;j<n;j++){let i=k;while(i<n&&!(r[i]>>j&1))i++;if(i===n)continue;[r[i],r[k]]=[r[k],r[i]];for(let h=k+1;h<n;h++)if(r[h]>>j&1)r[h]^=r[k];k++;}
 return k;
}
let exams=[];
for(let k=0;k<=3;k++){
 const A=[3,12,48].slice(0,k);let C=0;
 for(let b=0;b<1<<15;b++){const [v,u]=image(A,b);if(dualrank(v)<=2){C++;if(u)throw Error([k,b]);}}
 exams.push(C);
}
console.log(exams);
for(let N=1;N<=7;N++)for(let a=0;a<1<<N;a++)for(let b=0;b<1<<N;b++){
 const x=pc(a),y=pc(b),z=pc(a^b);
 if((x|y|z)&1||x<6||y<4||z<4)continue;
 if(N!==7||x!==6||y!==4||z!==4||pc(b&(a^b))!==1)throw Error("support classification");
}

```
