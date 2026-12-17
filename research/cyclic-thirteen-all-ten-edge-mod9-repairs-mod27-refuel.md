# All score-preserving ten-edge mod-9 frieze repairs on the thirteen-clock

The [sharp ten-edit mod-9 result](https://github.com/eliottcassidy2000/math/blob/ed2b41d223747fc7e5dd8675c21b5cca8f2277c4/research/cyclic-thirteen-score-preserving-ternary-exact-ten.md) supplied a theta. The [two minimal continuations of that particular theta](https://github.com/eliottcassidy2000/math/blob/e779274e4d8e4e5d2fdfc0b24214aff145d207b5/research/cyclic-thirteen-marked-theta-exact-four-edge-refuel-mod27.md) cost four fresh edits at mod 27, but could in principle have been unusually expensive. Exhausting the optimal first-digit support resolves that concern: **every** score-preserving ten-edge mod-9 repair takes at least four more edges if retained exactly at mod 27.

The mod-9 repairs consist of 18 translation orbits of connected thetas on nine active vertices and three translation orbits of directed ten-cycles. There are therefore **273 labelled optimum mod-9 tables** (234 theta tables and 39 ten-cycle tables). Exactly nine theta orbits admit a four-edge continuation, with 15 continuation choices in total across their nine anchored representatives. None of the ten-cycle tables admit one with at most four additions. In particular the **global mod-27 minimum is at least 11**, whereas the minimum with an optimum mod-9 table frozen is exactly 14. These are different optimization problems. A fresh mod-27 solution with 11–13 support positions, if any, must spend at least 11 already at mod 9.

## Complete enumeration of the optimum starting tables

Use the same score-preserving syndrome on the seven named mod-3 kernel vectors as the ten-edit proof. Each oriented edge contributes its wedge coordinate on this kernel and one entering/one leaving unit to the usual divergence. The bracket target on K is rank six with the all-ones vector in its radical, so at least seven active vertices are needed. Every active vertex has degree at least two, so at most ten are possible. Enumerate by active vertex count (all coefficients are in F3):

- At seven or eight active vertices, the integral triangle-coordinate parameterization used in the ten-edit proof suffices. Pin an active vertex to 0 by translation, solve the linear syndrome per vertex set, and enumerate the free coefficients. The same 560,579 candidate assignments give zero with support exactly ten, after extending the earlier test through ten.
- At nine active vertices, the degree surplus is two. There is either one degree-four vertex or two degree-three vertices. A nonzero balanced edge cannot be a bridge, as summing divergence on one side would give its nonzero flow alone. Thus the degree-four case is two cycles meeting at the degree-four vertex, possibly with a third disjoint cycle. Pin the meeting vertex to 0. Meeting-cycle length pairs are (3,7),(4,6),(5,5) without a further cycle; with a further cycle, lengths are (3,3)+4 and (3,4)+3. Hash cycle syndromes; match them to the deficit and require the indicated intersection. All counts are zero.
- The degree-three case is a theta, possibly with a disjoint cycle. Pin an endpoint at 0 and select the other endpoint from 1,…,6: swapping endpoints and retranslating represents each orbit exactly once at this stage. Over F3 the three consistently oriented path coefficients agree because their nonzero outgoing sum is zero. For a connected theta, path-length triples are (1,2,7),(1,3,6),(1,4,5),(2,2,6),(2,3,5),(2,4,4),(3,3,4). Hash the syndrome of two internally disjoint shorter paths and join the third at the target with either common coefficient. Deduplicate any equal-length path permutations. This yields the 18 connected theta representatives below. For disconnected theta-plus-cycle length triples, test (1,2,2),(1,2,3),(2,2,2),(1,2,4),(1,3,3),(2,2,3), with the remaining cycle length fixed by 10; no join succeeds.
- At ten active vertices all components are cycles. For partitions (3,7),(4,6),(5,5),(3,3,4) hash disjoint cycle sums, including both orientations, with least vertex marked to avoid repeated listing. There is no hit. For a single 10-cycle pin 0 and cut the oriented cycle at the opposite vertex; two length-five paths from 0 to that point must meet only at their ends and their syndromes must differ by the target. This gives 30 rooted tables, ten per translation orbit. Translation acts freely on every table, since a nontrivial shift would move each nonempty support orbit by 13 and there are just ten edges.

For the next digit use the unit first-six-vertex pivot and the [marked quotient recipe](https://github.com/eliottcassidy2000/math/blob/d3c272b23f04679c997bba114f6944adf1525f44/research/cyclic-thirteen-marked-theta-mod81-exact-two-versus-three-refuel.md): reduce the next Schur/score residual and each off-support column modulo the ten old columns. Test a zero target, single hits, a pair, a pair plus a single, and two disjoint pairs, with coefficients 1 or 2. The supplied replay checks every representative. The hit tables have exact integer representatives: lift the mod-27 score-preserving corrections as a circulation on their supports by cancelling integer divergence along a spanning forest with multiples of 27. No new positions are required by that normalization. This concerns arithmetic chart lifting, not a physical port.

## Exact representative bank and continuation replay

Charts in the list are ordered as 18 theta representatives followed by three ten-cycle representatives. Each triple encodes an upper-edge correction multiplier of 3, read modulo 3. The zero entries in the final answer for theta slots mean no successful continuation with four added edges.

```js
const A=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>i===j?0:[1,3,7,8,9,11].includes((j-i+13)%13)?1:-1));
const mm=x=>(x%3+3)%3,R=A.slice(0,6).map(w=>w.map(mm));for(let i=0;i<6;i++){let z=R.findIndex((w,j)=>j>=i&&w[i]);[R[i],R[z]]=[R[z],R[i]];const c=R[i][i];R[i]=R[i].map(x=>mm(x*c));for(let j=0;j<6;j++)if(j!==i){const c=R[j][i];R[j]=R[j].map((x,k)=>mm(x-c*R[i][k]));}}
const KK=Array.from({length:7},(_,j)=>Array.from({length:13},(_,i)=>i<6?mm(-R[i][j+6]):+(i===j+6)));
const C=[];for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)C.push({i,j,col:Array.from({length:13},(_,k)=>+(k===i)-+(k===j)).concat(KK.flatMap((u,a)=>KK.slice(a+1).map(v=>mm(u[i]*v[j]-u[j]*v[i]))))});
const DATA={A,C,records:[[[0,1,2],[0,7,2],[0,11,2],[1,3,1],[1,7,1],[3,8,1],[4,6,1],[4,10,2],[6,11,1],[8,10,1]],[[0,1,2],[0,4,2],[0,7,2],[1,2,1],[1,10,1],[2,11,1],[4,9,2],[7,8,2],[8,10,2],[9,11,2]],[[0,1,2],[0,4,2],[0,12,2],[1,7,1],[1,10,1],[3,5,2],[3,12,1],[4,6,2],[5,10,2],[6,7,2]],[[0,2,1],[0,6,1],[0,11,1],[2,4,2],[2,9,2],[3,6,2],[3,8,1],[4,5,2],[5,11,2],[8,9,1]],[[0,2,1],[0,6,1],[0,11,1],[2,4,2],[2,9,2],[4,10,2],[6,7,1],[7,12,1],[9,12,2],[10,11,2]],[[0,4,1],[0,9,1],[0,12,1],[1,4,2],[1,11,1],[2,3,2],[2,6,2],[2,11,2],[3,9,2],[6,12,2]],[[0,3,2],[0,7,2],[0,8,2],[3,8,1],[3,9,1],[4,11,2],[4,12,1],[5,7,1],[5,12,2],[9,11,1]],[[0,3,2],[0,10,2],[0,12,2],[2,4,2],[2,9,1],[3,4,1],[3,8,1],[5,8,2],[5,12,1],[9,10,1]],[[0,3,2],[0,8,2],[0,12,2],[1,7,2],[1,12,1],[3,4,1],[3,6,1],[4,11,1],[6,7,1],[8,11,2]],[[0,2,1],[0,4,1],[0,5,1],[1,3,2],[1,6,1],[2,4,1],[3,11,2],[4,12,2],[5,11,1],[6,12,1]],[[0,2,1],[0,3,1],[0,4,1],[1,4,1],[1,6,2],[2,6,1],[3,10,1],[4,8,2],[5,8,1],[5,10,2]],[[0,3,1],[0,4,1],[0,9,1],[1,4,1],[1,7,2],[2,4,1],[2,11,2],[3,11,1],[7,12,2],[9,12,1]],[[0,2,1],[0,5,1],[0,8,1],[1,2,2],[1,7,1],[3,5,1],[3,7,2],[5,10,2],[6,8,2],[6,10,1]],[[0,2,1],[0,5,1],[0,8,1],[2,11,1],[3,4,2],[3,5,1],[4,11,2],[5,10,2],[8,12,1],[10,12,2]],[[0,3,1],[0,4,1],[0,10,1],[1,3,2],[1,5,1],[2,4,2],[2,5,1],[5,8,2],[8,9,2],[9,10,2]],[[0,5,1],[0,6,1],[0,7,1],[1,6,1],[1,10,2],[4,7,2],[4,12,1],[5,8,1],[6,12,2],[8,10,1]],[[0,5,1],[0,6,1],[0,7,1],[1,6,1],[1,11,2],[2,7,2],[2,12,1],[5,9,1],[6,12,2],[9,11,1]],[[0,1,1],[0,10,1],[0,12,1],[1,9,1],[3,7,1],[3,12,2],[5,6,1],[5,10,2],[6,7,2],[6,9,2]],[[0,2,2],[0,3,1],[1,2,1],[1,11,2],[3,4,1],[4,7,1],[5,6,1],[5,7,2],[6,9,1],[9,11,1]],[[0,4,2],[0,7,1],[1,4,1],[1,5,2],[5,11,2],[6,10,2],[6,12,1],[7,10,1],[8,11,1],[8,12,2]],[[0,1,1],[0,4,2],[1,9,1],[3,4,1],[3,8,2],[5,6,1],[5,9,2],[6,11,1],[8,12,2],[11,12,1]]]};
function run(){
const {A,C,match}=DATA,n=13,m=(x,p)=>(x%p+p)%p,old=A.map(row=>row.slice());
for(const [L,h] of [[[0,9],6],[[0,4,1,6,12,9],-3],[[0,10,2,11,9],-3]])for(let k=1;k<L.length;k++){const i=L[k-1],j=L[k];old[i][j]+=h;old[j][i]-=h;}
function sch(B,p){
const R=Array.from({length:6},(_,i)=>Array.from({length:13},(_,j)=>m(j<6?B[i][j]:-B[i][j],p)));
for(let c=0;c<6;c++){const t=R.findIndex((v,i)=>i>=c&&v[c]%3);[R[c],R[t]]=[R[t],R[c]];let inv=1;while(m(inv*R[c][c],p)!==1)inv++;R[c]=R[c].map(x=>m(x*inv,p));for(let i=0;i<6;i++)if(i!==c){const a=R[i][c];R[i]=R[i].map((x,j)=>m(x-a*R[c][j],p));}}
const F=Array.from({length:7},(_,i)=>i+6);
return F.flatMap((i,k)=>F.slice(k+1).map(j=>m(B[i][j]+R.reduce((z,row,u)=>z+B[i][u]*row[j],0),p)));
}
const oe=new Set("0,9 0,4 1,4 1,6 6,12 9,12 0,10 2,10 2,11 9,11".split(" "));
function lift(B,M,L){
 const er=B.map(w=>w.reduce((z,x)=>z+x)).concat(sch(B,3*M));
 if(er.some(x=>x%M))throw Error("prior precision");
 const T=er.map(x=>m(-x/M,3)),basis=[];
 const red=(v,w)=>{v=v.map(x=>m(x,3));for(const b of basis){const x=v[b.k];if(x){for(let i=b.k;i<v.length;i++)v[i]=m(v[i]-x*b.v[i],3);if(w)for(let i=0;i<w.length;i++)w[i]=m(w[i]-x*b.w[i],3);}}return v;};
 L.forEach((x,i)=>{const w=L.map((_,j)=>+(i===j)),v=red(x.col,w),k=v.findIndex(Boolean);if(k>=0){const t=v[k];basis.push({k,v:v.map(x=>m(t*x,3)),w:w.map(x=>m(t*x,3))});basis.sort((a,b)=>a.k-b.k);}});
 const rest=C.filter(x=>!L.includes(x));const choose=(extra)=>{
  const t=T.slice();for(const [i,c] of extra)for(let j=0;j<t.length;j++)t[j]=m(t[j]-c*rest[i].col[j],3);
  const w=L.map(()=>0);if(red(t,w).some(Boolean))return null;
  const R=B.map(v=>v.slice()),ed=[];
  function edit({i,j},c){let u=c===2?-1:c;R[i][j]+=M*u;R[j][i]-=M*u;if(c)ed.push([i,j,u]);}
  L.forEach((a,k)=>edit(a,m(-w[k],3)));for(const [i,c]of extra)edit(rest[i],c);
  return {R,ed};
 };
 const idx=Array.from({length:T.length},(_,i)=>i).filter(i=>!basis.some(x=>x.k===i));
 const bits=v=>idx.reduce(([a,b],j,i)=>[a|((v[j]===1?1:0)<<i),b|((v[j]===2?1:0)<<i)],[0,0]);
 const tl=bits(red(T)),pt=rest.map(x=>bits(red(x.col))),fac=(z,t)=>t===1?z:[z[1],z[0]];
 return {choose,idx,tl,pt,rest,rank:basis.length};
}
const add=(a,b,c,d)=>[(a&~(c|d))|(c&~(a|b))|(b&d),(b&~(c|d))|(d&~(a|b))|(a&c)];const hash=z=>z.join(),neg=z=>[z[1],z[0]],mul=(z,c)=>c===1?z:neg(z);

const records=DATA.records,out=[];
for(const es of records){
 const L=C.filter(({i,j})=>es.some(v=>v[0]===i&&v[1]===j)),B=A.map(row=>row.slice());
 for(const [i,j,c]of es){B[i][j]+=3*c;B[j][i]-=3*c;}
 const F=lift(B,9,L),pt=F.pt;let best=5,W=null,count=0;
 const K=new Map(),P=new Map();
 function take(ls){const r=F.choose(ls);if(!r)throw Error("syndrome");if(ls.length<best){best=ls.length;W=null;count=0;}if(ls.length===best){count++;W??={extra:ls.map(([i,x])=>[F.rest[i].i,F.rest[i].j,x]),ed:r.ed,base:es};}}
 if(F.tl.every(x=>!x))take([]);
 for(let i=0;i<pt.length;i++)for(let x=1;x<=2;x++){const k=hash(mul(pt[i],x));if(!K.has(k))K.set(k,[]);K.get(k).push([i,x]);}
 for(const v of K.get(hash(F.tl))??[])take([v]);
 if(best>=2)for(let i=0;i<pt.length;i++)for(let j=i+1;j<pt.length;j++)for(let a=1;a<=2;a++)for(let b=1;b<=2;b++){
   const u=add(...mul(pt[i],a),...mul(pt[j],b)),k=hash(u);if(!P.has(k))P.set(k,[]);P.get(k).push({u,ij:[[i,a],[j,b]]});
   if(k===hash(F.tl))take([[i,a],[j,b]]);
 }
 if(best>=3)for(const arr of P.values())for(const x of arr)for(const v of K.get(hash(add(...F.tl,...neg(x.u))))??[])if(x.ij[1][0]<v[0])take([...x.ij,v]);
 if(best>=4)for(const arr of P.values())for(const x of arr)for(const y of P.get(hash(add(...F.tl,...neg(x.u))))??[])if(x.ij[1][0]<y.ij[0][0])take([...x.ij,...y.ij]);
 out.push({best,count,W,rank:F.rank});
}
return out;}
const z=run();
if(z.slice(0,18).map(x=>x.best===4?x.count:0).join()!=="1,2,2,0,0,0,1,2,2,1,2,2,0,0,0,0,0,0"||z.slice(18).some(x=>x.best!==5)||z.some(x=>x.best<4))throw Error("continuation census");
```
Archive perspectives: [prefix Smith observability](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86), [the marked skew-Sylvester matrix tower](https://github.com/eliottcassidy2000/math/commit/afa91816f381c861d43dabfa1f514aa03cc3264b), and [Petersen versus triangle read budgets](https://github.com/eliottcassidy2000/math/commit/6ff6b14caed36f5aab2ad1f581892c807253ffb1).
