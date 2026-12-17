# Five-gram slot ten: period 5 with two exceptions, or period 15 with one

For the [universal width-fifteen gap-ten bit](https://github.com/eliottcassidy2000/math/blob/01b8212b0337ed9f339919da327ee126e497f509/research/gilbreath-fivegram-slot-ten-one-universal-bit.md), the optimal (eventual period, number of exceptions) frontier is **(5,2) and (15,1)**. Every eventual period is a multiple of 5, even in the common-start model. At period 5 the only minimum exception sets are **{2,10}** and **{2,16}**. Concretely:
- Background 1 on residues 1,2,3 mod 5, with patches 2→0 and 10→1.
- Background 1 on residues 0,1,2,3 mod 5, with patches 2→0 and 16→0.

Both rules work with separate starts. This is a wheel-model result, not a consecutive-prime claim.

## Why every period contains 5

Use literal common-start witnesses plus two unbounded families anchored at 4 and 10. Every variable half-gap in a family is substituted into the entire tape, giving the same symbolic five-gram record and different eventual first failures, checked by the signs of affine folds. For these two families the local admissible sets have a common variable residue at **every prime through 31 except 5**; at 5 each has an allowed residue separately. At 2 all the gaps are already doubled, so no restriction on the half-gap value is needed. Above 31 the union of the required sites cannot fill every residue.

For any proposed period p coprime to 5, prescribe a jointly allowed variable digit at each shared prime. CRT fills an unbounded common residue class modulo p for the two families: only the gcd of p and the odd primorial through 31 matters. If a finite patch list is avoided, the same background color must be opposite to both anchors, so 4 and 10 would share their color. The literal common-wheel 4↔10 witness rules this out.

## Why the smaller periods need two exceptions

At periods 5 and 10 the unbounded families can place the free gap in every residue class modulo the proposed period consistent with its residue mod 5. Let b(x) denote the periodic background and c(x) the actual bit. The family anchored at 2 forces c(2)≠b(2). The families at 4 and 16 force c(4)≠b(16) and c(16)≠b(10). If 4, 10 and 16 were all unpatched, these two inequalities would force c(4)=c(10), impossible. At period 5, the family anchored at 10 forces c(10)≠b(4). Alongside the direct 4↔10 edge this gives c(4)=b(4), so the necessary second patch must hit 10 or 16. The two explicit rules above meet that lower bound. The fixed period-15 rule from the source gives one patch, and zero patches cannot work because of the unbounded anchor-2 family. This establishes the full Pareto frontier.

## Replay

The families are stored as (fixed anchor, free placeholder, two tapes, sample depths). Exact folding at infinity is lexicographic in slope and intercept. The table checking the upper rules is the five-template-anchor residue table from the linked source; its entries are necessary, not sufficient for realization.

```js
const W=[[16,45,[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2],[6,5]],[2,47,[1,2,4,8,16,2,4,8,16,47,4,8,16,2,4],[1,2,4,8,16,47,4,8,16,2,4,8,16,2,4],[6,5]],[4,51,[1,2,4,8,16,2,4,8,16,51,8,16,2,4,8],[1,2,4,8,16,51,8,16,2,4,8,16,2,4,8],[6,5]],[8,89,[1,2,4,8,16,2,4,8,16,89,16,2,4,8,16],[1,2,4,8,16,89,16,2,4,8,16,2,4,8,16],[6,5]],[10,9,[1,2,4,8,10,8,10,8,10,9,8,10,8,10,2],[1,2,4,8,10,8,10,9,8,10,8,10,8,10,2],[9,7]],["4,10",null,[1,2,4,8,10,8,10,8,75,4,8,10,8,75,1],[1,2,4,8,10,8,75,4,8,10,8,10,8,75,1],[8,6]]];
const P=[3,5,7,11,13,17,19,23,29,31];
function deck(w){return JSON.stringify([w.slice(0,5),w.slice(-5),w.slice(4).map((_,i)=>w.slice(i,i+5).join()).sort()]);}
function allowed([r,t,a,b],p,v=t){
 const S=new Set([0]);for(const w of [a,b]){let x=0;for(let y of w){x=(x+(t!==null&&y===t?v:y))%p;S.add(x);}}
 return S.size<p;
}
function dep(w,t=null){
 let A=w.map(x=>x===t?[1,0]:[0,x]),d=0;
 while(A.length&&A[0][0]===0&&A[0][1]===1){
  A=A.slice(1).map(([m,b],i)=>{let x=m-A[i][0],y=b-A[i][1];return x<0||x===0&&y<0?[-x,-y]:[x,y];});d++;
 }return d;
}
for(const F of W){
 const [r,t,a,b,D]=F;const sym=w=>w.map(x=>x===t?'X':x);
 if(deck(sym(a))!==deck(sym(b))||[dep(a),dep(b)].join()!==D.join()||dep(a,t)===dep(b,t)||!P.every(p=>allowed(F,p)))throw Error('witness');
 if([a[9],b[9]].sort((x,y)=>x-y).join()!==(t===null?r:[r,t].sort((x,y)=>x-y).join()))throw Error('anchors');
}
const A=W.find(f=>f[0]===4),B=W.find(f=>f[0]===10);
for(const p of P)if(p!==5&&!Array.from({length:p},(_,r)=>r).some(r=>allowed(A,p,r)&&allowed(B,p,r)))throw Error('CRT');
if(W.slice(0,5).map(f=>[f[0],f[1]%5].join(':')).join()!=='16:0,2:2,4:1,8:4,10:4')throw Error('patch lower');
const C=[[2,2],[4,6],[8,14],[10,9],[16,0]], g=[
 x=>x===2?0:x===10?1:+[1,2,3].includes(x%5),
 x=>x===2||x===16?0:+[0,1,2,3].includes(x%5)];
for(const h of g){if(h(4)===h(10))throw Error('edge');for(const [a,s] of C)if(h(a)===h(150+s))throw Error('tail');}
```
