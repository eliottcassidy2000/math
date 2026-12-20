# A six-pattern repair margin at any number of forced anchors

[The arbitrary-anchor corner theorem](https://github.com/eliottcassidy2000/math/blob/700d1a132a004e354f8000119c010deb9e19464e/research/lagrange-bsd-log-vandermonde-many-forced-anchors.md) allows two packed ends per interval. [Hardy's curvature bound](https://github.com/eliottcassidy2000/math/blob/bc34593d6ac56eeb98b63af69f5fadec627225c1/research/hardy-bsd-all-prime-vandermonde-arbitrary-pinned-blocks.md) prices full interior cuts, while [Neményi's one-prefix margin](https://github.com/eliottcassidy2000/math/blob/88e30d1902950fc315e11ebb11817428af4fc60f/research/nemenyi-bsd-log-weighted-jet-six-competitor-margin.md) also includes near-corner splits. The same six-pattern list works at **every** block with arbitrary fixed exterior marks. This supplies the exact score of the best global noncorner configuration, not just an estimate among cut vertices.

Use the same finite consecutive host, a nonempty set of anchors, fixed occupancies, and strictly increasing strictly concave pair potential as in the corner theorem. Linear reward slopes may differ by interval. Call a block defective if its selected labels are flush with neither end (empty or full blocks are not defective). If at least b blocks are required to be defective and the constraint is feasible, every minimizer has **exactly b** defective blocks; each comes from the following list of at most six. All other blocks are packed.

In a block of occupancy t with slack d write P_e(c) for the pattern in a window of slack e with its first c labels low and the rest shifted by e. Relative to the original low left boundary, the six candidates are:
- P_d(1) and P_d(t−1), when t≥2 and d≥1.
- P_1(0) and P_1(t−1), when t≥1 and d≥2.
- Translate P_1(1) and P_1(t) by d−1, under the same condition.

Omit duplicates and any packed original corner. These are two full interior splits, two one-notch shapes near the bottom, and their reflections near the top. For b=1 and m nontrivial blocks, at most 6m·2^(m−1) global candidates suffice. For b≥1 the corresponding count is at most binom(m,b)6^b 2^(m−b).

**One-block proof.** Put the slack into nonnegative jump coordinates indexed by cuts 0,…,t, with sum d including unused slack at t. The two packed corners each spend all d at one of the end cuts. An integer label choice is defective exactly when neither end jump exceeds d−1. Cutting off these two vertices leaves an integral polytope: any vertex is a full jump at an interior cut or a mass d−1 at one end plus a unit jump elsewhere. Indeed, unless an end cap is saturated exactly one jump is positive at a vertex. After saturating one cap, the residual unit mass has those ordinary simplex vertices. Both caps can be saturated together only when d≤2, which gives one of the listed forms (or just the interior simplex when d=1). The strictly concave objective with exterior fixed thus has no minimum away from a retained vertex. For the full jumps, strict cut concavity proved in the arbitrary-anchor theorem reduces to c=1,t−1. For either notch family shrink the allowed window to one of slack one. Every exterior label of the old window is still exterior to this smaller window, so precisely the same cut concavity applies. The allowed range is 0≤c≤t−1 at the bottom or 1≤c≤t at the top; choose its endpoints. This works for any potential covered by that theorem, without freezing exterior distances to their packed values.

**Global proof and perturbation.** Pick any b defective intervals of a minimizing configuration. If an unpicked interval were also defective, holding all other labels fixed one could make it packed and strictly lower cost by the original theorem, retaining at least b defects. Thus all unpicked intervals are packed. In each of the picked intervals apply the one-block result while retaining its defect. This gives the candidate counts without assuming independent orientations. For b=1 the difference Δ between the best such configuration and the unrestricted optimum is the exact positive all-prime margin against all nonpacked sets (∞ if none exists). A perturbation of oscillation <Δ on the full feasible configurations preserves packing, even when the new potential is not concave. This condition is about score differences on every feasible configuration, not only the retained candidates for the unperturbed objective. No statement is made about the manuscript's actual endpoint or arithmetic transfer.

Exact BigInt replay for the log potential with lambda in {−log 3,−log 2,0,log 2,log 3} checks **all** minimizing nonpacked sets in 27,490 fixtures, with 154,570 full objective evaluations.
```js
function verifyAnchors(){
const sub=(lo,hi,n)=>{if(!n)return [[]];if(hi-lo+1<n)return [];const out=[];for(let a=lo;a<=hi-n+1;a++)for(const t of sub(a+1,hi,n-1))out.push([a,...t]);return out};
const choices=A=>A.reduce((S,C)=>S.flatMap(s=>C.map(c=>s.concat(c))),[[]]);
const V=A=>A.reduce((x,y,j)=>A.slice(0,j).reduce((v,z)=>v*BigInt(y-z),x),1n);
const score=(A,g)=>{const s=A.reduce((x,y)=>x+y,0);return g>0?[V(A),BigInt(g)**BigInt(s)]:g<0?[V(A)*BigInt(-g)**BigInt(s),1n]:[V(A),1n]};
let n=0,words=0;
for(let h=3;h<=10;h++)for(let m=1;m<=Math.min(3,h-1);m++)for(const forced of sub(0,h-1,m)){
 const R=[-1,...forced,h],C=R.slice(1).map((b,i)=>b-R[i]-1);
 for(const K of choices(C.map(c=>Array.from({length:c+1},(_,x)=>[x])))){
  const P=K.map((k,i)=>sub(R[i]+1,R[i+1]-1,k));
  const T=P.map((x,i)=>{const k=K[i];if(!k)return [[]];return [x[0],x.at(-1)].filter((a,j)=>!j||a.join()!==x[0].join())});
  const arr=(a,t,c,e)=>Array.from({length:t},(_,i)=>a+i+(i>=c?e:0));
  const U=K.map((t,i)=>{const a=R[i]+1,d=C[i]-t,Z=[];if(d&&t>1)Z.push(arr(a,t,1,d),arr(a,t,t-1,d));if(d>=2&&t)Z.push(arr(a,t,0,1),arr(a,t,t-1,1),arr(a+d-1,t,1,1),arr(a+d-1,t,t,1));return Z.filter(z=>!T[i].some(w=>String(w)===String(z)))});
  const corners=new Set(U.flatMap((_,i)=>choices(T.map((w,j)=>i===j?U[j]:w)).map(s=>s.join())));
  const packed=new Set(choices(T).map(s=>s.join()));
  const S=choices(P).filter(s=>!packed.has(s.join()));if(!S.length){if(corners.size)throw Error("false candidate");continue;}
  for(const g of [-3,-2,0,2,3]){
   let best=null,out=[];
   for(const l of S){const a=forced.concat(l).sort((a,b)=>a-b),s=score(a,g);
    const cmp=best?s[0]*best[1]-best[0]*s[1]:-1n;
    if(cmp<0n){best=s;out=[]}
    if(cmp<=0n)out.push(l.join());
   }
   if(out.some(x=>!corners.has(x)))throw Error([h,forced,K,g,out]);
   n++;words+=S.length;
  }
 }
}
return {n,words};
}
const r=verifyAnchors();
if(r.n!==27490||r.words!==154570)throw Error(JSON.stringify(r));
```
