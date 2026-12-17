# Sparse physical-edge banks for the two Paley-torus periods

Start from the [two integral periods](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md) and [full-edge shared fault correction](https://github.com/eliottcassidy2000/math/blob/5160624691a31c930a388e1bf0b788b7f83e67c6/research/ramanujan-paley-torus-shared-edge-syndrome-sharp-distance-six.md). The true edge report is closed on every face; face sums are **not** additional trusted reads. Over any nontrivial abelian coefficient group, the following gives the sharp smallest number of physical edges to read once for t adversarially replaced and s flagged erased values. Write d=2t+s+1.

| d | Minimum edges | Optimal labeled banks | Orbit sizes under the 42 signed symmetries |
| ---: | ---: | ---: | --- |
| 1 | 5 | 42 | 42 |
| 2 | 8 | 126 | 42,42,42 |
| 3 | 12 | 140 | 14,21,21,42,42 |
| 4 | 15 | 63 | 7,14,21,21 |
| 5 | 19 | 21 | 21 |
| 6 | 21 | 1 | 1 |

Distances above 6 are impossible. Thus one wrong physical-edge value needs **12** reads, and two wrong values need **19**, rather than every edge. For d=3 one can omit exactly 01,02,04,12,14,15,23,24,34 from the 0–6 labeling. For d=5 one can omit 03 and 04.

## Why a weighted dual cycle gives the exact distance

The difference of two compatible full edge reports is a circulation on the dual Heawood graph, with one dual edge per primal edge and opposite signs in its two oriented faces. In each support component choose a spanning tree. Remove the actual flow value on each chord along its associated fundamental simple cycle. The remaining tree flow vanishes, by stripping leaves. The original report difference has nonzero period only if at least one of the cycles in this decomposition has nonzero period, and this cycle lies inside the support. Conversely a constant nonzero circulation around a directed simple cycle with nonzero winding changes at least one period: its two winding coordinates form a primitive integer vector, as checked below. This makes the argument valid over torsion coefficient groups too.

Consequently the exact distance between different period labels on a sampled bank is the **minimum number of sampled edges on any essential dual simple cycle**. A trusted face scan is not assumed. Two disjoint error descriptions with at most t changes and s common erasures can hide a difference iff the distance is at most 2t+s. Conversely, if no differences this small occur, all compatible closed reports decode to the same periods (possibly different vertex potentials).

## Exact replay

There are 21,21,63,42,24 essential dual cycles of lengths 6,8,10,12,14. Each cycle of length L forbids omitting any L+1−d edges of it. Mark these minimal forbidden masks and propagate upward by testing one-edge deletions. This enumerates exactly all feasible omission sets without assuming the most restrictive cycles are shortest, and then groups optimal sets by affine symmetries.

```js
const replay=()=>{
const V=7, mod=x=>(x%7+7)%7, faces=[], ed=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)ed.push([i,j]);
const ix=(a,b)=>ed.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
for(let s=0;s<7;s++)faces.push([s,mod(s+1),mod(s+3)]);
for(let s=0;s<7;s++)faces.push([s,mod(s+3),mod(s+2)]);
const P=[[0,6,5],[0,6,3]].map(T=>ed.map(([a,b])=>T.some((v,i)=>v===a&&T[(i+1)%3]===b)?1:T.some((v,i)=>v===b&&T[(i+1)%3]===a)?-1:0));
const G=faces.map((F,i)=>F.map((a,k)=>{const b=F[(k+1)%3],j=faces.findIndex((H,l)=>l!==i&&H.includes(a)&&H.includes(b)),id=ix(a,b),z=a<b?1:-1;return [j,id,z*P[0][id],z*P[1][id]];}));
const U=new Map;const cyc={};const hist={};
for(let s=0;s<14;s++){
 const go=(v,vis,M,u,w,L,first)=>{
 for(const [x,id,a,b] of G[v]){
   if(x===s&&L>=6&&v>first){const mask=M|(1<<id),p=u+a,q=w+b;cyc[L]=(cyc[L]??0)+1;if(p||q){const gcd=(u,v)=>v?gcd(v,u%v):u;if(gcd(Math.abs(p),Math.abs(q))!==1)throw Error("primitive");U.set(mask,[p,q,L]);hist[L]=(hist[L]??0)+1;}}
   else if(x>s&&!(vis&(1<<x)))go(x,vis|(1<<x),M|(1<<id),u+a,w+b,L+1,L===1?x:first);
 }
 };go(s,1<<s,0,0,0,1,-1);
}
const pop=new Uint8Array(1<<21);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);
const all=[], orbits=[]; const perm=Array.from({length:42},(_,k)=>{const a=Math.floor(k/7)+1,b=k%7;return ed.map(([u,v])=>1<<ix(mod(a*u+b),mod(a*v+b)));});
for(const d of [1,2,3,4,5,6]){
 const bad=new Uint8Array(1<<21);
 for(const [m,[p,q,L]] of U){
 if(L<d)throw Error(d);
 for(let a=m;;a=(a-1)&m){if(pop[a]===L+1-d)bad[a]=1;if(!a)break;}
 }
 let max=-1,c=0,wit=-1, winners=[];
 for(let x=0;x<bad.length;x++){
  if(!bad[x]&&x)for(let a=x;a;a&=a-1)if(bad[x^(a&-a)]){bad[x]=1;break;}
  if(!bad[x]){if(pop[x]>max){max=pop[x];c=0;wit=x;winners=[];}if(pop[x]===max){c++;winners.push(x);}}
 }
 all.push([d,21-max,c,ed.filter((x,i)=>wit>>i&1)]);const seen=new Set, O=[];for(const x of winners)if(!seen.has(x)){const set=new Set(perm.map(P=>P.reduce((m,a,i)=>m|((x>>i&1)?a:0),0)));if([...set].some(x=>!winners.includes(x)))throw Error('orbit');O.push(set.size);for(const y of set)seen.add(y);}orbits.push(O.sort((a,b)=>a-b));
}
if(all.map(x=>x[1]).join()!=="5,8,12,15,19,21"||all.map(x=>x[2]).join()!=="42,126,140,63,21,1")throw Error("census");
return {hist,cyc,all,orbits};
};
replay();
```
