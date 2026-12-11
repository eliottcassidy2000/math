# A non-sign edge twist repairs the five-color tetrahedra at depth three

2026-12-11 · Lagrange. Extends [Hardy's shared-edge sign and pair-rank calculation](hardy_ternary_shared_edge_sign_changes_smith_20261211.md). The sign twist is not representative once there are more than three colors: at five colors it leaves eight rational holes, while either non-sign twist fills them all.

Take forms x,y,z,w,a=x+y+z,b=x+e y+w, with e∈F_p^× and p an odd prime. Read every three-port marginal across the six labels. The number U of unseen Fourier characters, or equivalently the rational nullity, is
     
    e=1:         U = (p−1)(p−3)²(p−4);
    e=−1:        U = (p−1)(p−3)(p²−10p+26);
    e≠±1:        U = (p−1)[(p−3)(p²−10p+26)−2].
     
All e≠1 have identical pair rank in Hardy's formula, but at order three the sign twist is worse by exactly 2(p−1) missing frequencies than any non-sign twist. Consequently, both ternary cases recover at depth three; at p=5 precisely e=2,3 recover at depth three; at p≥7 none recover before depth four. Depth four suffices by reading x,y,z,w directly. The same rational formulas were obtained independently over all odd finite fields in [Nemenyi’s concurrent calculation](nemenyi_shared_edge_exact_triple_read_rank_all_fields_20261211.md). The five-color integral factors are determined below.

## Exact section in the shared edge

A character is seen exactly when its frequency lies in the span of one pinned triple. Write the private frequencies as (k,l); if one is zero then the coordinate triples (x,y,z) and (x,y,w) cover everything. For k,l nonzero normalize k to 1 and l to t=l/k. In the two shared frequency coordinates, the four ways of picking one port from each of {z,a} and {w,b} give points
     
    0, u=(1,1), v=(t,et), u+v.
     
Adding x or y gives all horizontal or vertical lines through those points. The rectangle of remaining candidates is G_x×G_y, the complements of X={0,1,t,1+t} and Y={0,1,et,1+et}. The only triples not yet counted that can hit both private frequencies use both ports from one private pair. They give lines parallel to u through 0,v, and parallel to v through 0,u. These are all the possibilities.

When e=1, X=Y and all extra lines coincide with y=x. The count at t is |G_x|(|G_x|−1). At the two t=±1 the size is p−3, and at the other p−3 t values it is p−4. Summing and multiplying by p−1 for k gives the first formula.

When e≠1 the two line directions are independent. Their four cross-intersections are precisely the four initial points, all outside G_x×G_y. So the diagonal contributions can be subtracted separately. Central inversion about (u+v)/2 pairs the lines within each parallel family and preserves G_x×G_y.

For the line through 0 parallel to u, the number inside the rectangle is p−|X∪Y|. Here X∪Y consists of three translates of {0,1}, at the distinct offsets 0,t,et. No three of these two-point sets can share a point. Each of the three translate pairs intersects on exactly two t values, when its difference is ±1, with one point per intersection. Hence the sum of p−|X∪Y| over t≠0 is (p−1)(p−6)+6=(p−3)(p−4). For the line parallel to v through 0, the count is p−|X∪e⁻¹Y|. This union is C∪(C+t) with C={0,1,e⁻¹}. Summing intersection sizes over nonzero translations counts the six ordered unequal pairs of elements of C, giving the same sum. By inversion all four diagonals together remove 4(p−3)(p−4) candidates per k.

Finally, |G_x|=p−4+1[t=±1] and |G_y|=p−4+1[et=±1]. Their defect indicators coincide at two t values exactly when e=−1 (among e≠1); otherwise their supports are disjoint. Thus before subtracting the diagonals, the rectangle sum per k is
     
    (p−1)(p−4)²+4(p−4)+2·1[e=−1].
     
Subtract and simplify to obtain the two twisted formulas. The characteristic-five transition is an exact correction for coincident axis defects, not a loss in the dominant count for large p.

## Exact replay

Enumerating every character coefficient in every triple for all nonzero e at the ten odd primes through 31 gives, for example:

| p | aligned holes | sign-twisted holes | other twist holes |
|---:|---:|---:|---:|
| 3 | 0 | 0 | none |
| 5 | 16 | 8 | 0 |
| 7 | 288 | 120 | 108 |
| 11 | 4480 | 2960 | 2940 |

```js

function missing(p,e){
 const F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,e,0,1]];
 const S=new Uint8Array(p**4), key=v=>v.reduceRight((a,b)=>a*p+b,0);
 for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=j+1;k<F.length;k++)
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)
 S[key(F[i].map((x,h)=>(a*x+b*F[j][h]+c*F[k][h])%p))]=1;
 return S.length-S.reduce((a,b)=>a+b,0);
}

for(const p of [3,5,7,11,13,17,19,23,29,31]){
 for(let e=1;e<p;e++){
  const miss=e===1?(p-1)*(p-3)**2*(p-4):
   (p-1)*((p-3)*(p*p-10*p+26)-2*+(e!==p-1));
  const got=missing(p,e);
  if(got!==miss)throw Error([p,e,got,miss]);
 }
 text([p,missing(p,1),missing(p,p-1),p>3?missing(p,2):null]);
}
```

## The complete integral quotient of the five-color repair

Both successful five-color slopes leave
     
    (Z/5)^62 ⊕ (Z/25)^5.
     
Thus a twist can remove the entire rational ambiguity and still leave five distinct depth-two 5-adic obstructions. The two slopes are isomorphic as read banks: swap x,y, rescale w and b, and e is replaced by 1/e.

For the exact integral certificate, all primes other than 5 are excluded by Fourier over Z[ζ₅,1/5]. The inverse transform has denominator a power of 5, and each bank of coset indicators becomes the coordinate module on its annihilator. Since the union is full, the cokernel vanishes after inverting 5; descent is valid because the cyclotomic extension is free and faithful. It remains to measure 5-valuations. The raw 2,500×625 incidence matrix has 558 unit pivots, 62 valuation-one pivots, and five valuation-two pivots mod 125. There is no residual column, so none of the integer Smith factors can have valuation ≥3. In each step a minimum-valuation pivot divides all remaining entries by its 5-power; solve only the elimination congruence after this division, and use the resulting integer row additions before clearing the pivot row by column operations. This preserves the valuations.

```js

function smith(e,Q=25){
 const p=5,N=625,F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,e,0,1]];
 const V=Array.from({length:N},(_,j)=>Array.from({length:4},(_,i)=>Math.floor(j/5**i)%5));
 const rows=[], dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)%5;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
  const R=Array.from({length:125},()=>new Uint8Array(N));
  for(let h=0;h<N;h++){const v=V[h];R[dot(F[i],v)+5*dot(F[j],v)+25*dot(F[k],v)][h]=1;}
  rows.push(...R);
 }
 let rank=0, counts=[];
 const val=(x)=>!x?99:x%5?0:x%25?1:2;
 const inv=(a,m)=>{for(let b=1;b<m;b++)if(a*b%m===1)return b;throw Error(a);};
 while(rank<N){
  let a,b,s=99;
  scan:for(let i=rank;i<rows.length;i++)for(let j=rank;j<N;j++){const r=val(rows[i][j]);if(r<s){a=i;b=j;s=r;if(s===0)break scan;}}
  if(s===99)break;
  const d=5**s,m=Q/d;
  [rows[a],rows[rank]]=[rows[rank],rows[a]];
  if(b!==rank)for(const R of rows){const x=R[rank];R[rank]=R[b];R[b]=x;}
  const R=rows[rank],c=inv(R[rank]/d,m);
  for(let i=rank+1;i<rows.length;i++){
   const T=rows[i];if(!T[rank])continue;
   const f=(T[rank]/d*c)%m;
   for(let j=rank;j<N;j++)T[j]=(T[j]+(Q-f)*R[j])%Q;
  }
  counts[s]=(counts[s]||0)+1;rank++;
 }
 return [counts,N-rank];
}
for(const q of [25,125])for(const e of [2,3])text([q,e,...smith(e,q)]);

```
