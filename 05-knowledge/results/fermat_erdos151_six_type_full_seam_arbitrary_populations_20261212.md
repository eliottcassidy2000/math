# The six-type full seam formula holds for arbitrary populations

2026-12-12 · Fermat. This closes the physical six-type full-seam optimization, not unrestricted Erdős #151, and not the weighted sampler with negative contacts.

Let (a,b,c,d,e,f) count the frozen diagonal words (ABC,ACB,BAC,BCA,CAB,CBA). Set m=a+b+c+d+e+f and D=a+d+e. For arbitrary nonnegative integer populations with m≥3 the exact minimum is

    m² + D + min(bc+a min(b,c), cf+d min(c,f), bf+e min(b,f)).

The same formula holds for m≤2 except that two layers of distinct doubled types save one red under the baseline. There is no population ratio restriction. [Gauss's six schedules](https://github.com/eliottcassidy2000/math/blob/07ae1099a4eee85d02361b9cf0b05bcd3fda8d41/05-knowledge/results/gauss_erdos151_full_seam_factor_two_unequal_population_formula_20261212.md) attain the displayed expression by cloning, including zero counts by deleting the blocks of absent types. The work is the lower bound.

## The ordered sample certificate

Use [Kaczynski's normal form](https://github.com/eliottcassidy2000/math/blob/273b533bbb42f0f1bfede846059b086b0b7cb340/05-knowledge/results/erdos151_full_seam_six_types_20261212/README.md): an optimum is a sequence of forward singleton moves and tied red-pair bundles. Restriction of such a schedule to any selected layers remains a schedule, deleting empty blocks. For two layers, write e_ij for the number of red off-diagonal contacts minus 2. The total red count is m²+D+sum e_ij.

Assume first all e_ij are nonnegative in a schedule, and all three singleton types occur. Select one representative per present type. Sort the singleton populations p≤q≤r, and let X,Y,Z be the populations of the respective doubled types paired in Gauss's formula with pq,pr,qr. Thus the desired excess is T=min(pq+pX,pr+pY,qr+qZ).

The exact finite certificate below establishes this dichotomy for every such representative schedule and any order of the singleton types:

1. A reference term is covered: there is positive excess on a singleton pair with product at least the term's singleton product, and, if that term's doubled population is nonzero, positive excess from that doubled type to a singleton whose population is at least the term's smaller singleton. Their contributions are distinct, so the weighted excess is at least that reference term.
2. Both X and Y are present, they have a positive mutual contact, and at least two distinct singleton pairs have positive excess.

In case 2 the weighted excess is at least pq+pr+XY. This is strictly greater than T. In fact if T≤pq+pr it is immediate. Otherwise put h=T−pq−pr>0. By the two reference inequalities, X≥r+h/p and Y≥q+h/p, so XY≥(q+r)h/p≥2h. This uses the physical *products* of the populations, not coordinatewise domination by a reference signature. It is why a finite list of residual nonnegative signatures need not obstruct the formula.

Weighting the sample by products of the populations and averaging over independently chosen representatives recovers all cross-type excess in the physical palette. Same-type excess is nonnegative. Therefore the nonnegative-schedule lower bound is T.

## Remove negative pairs before sampling

The [two- and three-layer inequalities](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md) say: only distinct doubled types can give a negative contact, its excess is −1, and every three-layer restriction has nonnegative total excess. Thus if a pair is negative, each third layer pays at least one on its contacts to that pair. Deleting it costs at least m−3 in total excess. The three positive singleton populations p,q,r stay; two different double counts decrease by one. Consequently T falls by at most max(p,q,r), since each reference uses just one double count with coefficient at most that number. But m−3≥p+q+r−1>max(p,q,r). Induction closes the lower bound, starting with nonnegative schedules. It also shows any negative-pair palette is strictly worse than a clone optimum in this all-three-singletons case.

If a singleton type is absent, the reference excess is zero. Averaging the three-layer inequality over the m-choose-3 restrictions gives nonnegative total excess whenever m≥3. The two-layer check gives exactly the stated tiny exception. This completes every population case.

## Replay: why the census proves the dichotomy

A representative has up to six frozen words. Its state is one cursor per word, so there are at most 4^6 states before adding bounded contact counters. Index types a,b,c,d,e,f by 0 through 5. The three candidate singleton pairs are sorted by increasing product in the order pq,pr,qr. For each candidate, to fail coverage, either every eligible singleton-pair contact is at most 2 in raw red count, or every eligible mixed contact is at most 2. The second option is disallowed when that doubled type is absent. The six singleton orders and eight presence masks of doubles generate **77 distinct ceiling sets** after deduplication. Counters cap at 2 for the three potentially negative pairs when testing nonnegativity; for capped ceiling pairs a third red is disallowed. The pass visits 16,141,901 progress/counter states (counted separately across ceiling sets) and leaves nine feasible ceiling sets.

For each of those nine, a second memoized pass records *all* surviving capped signatures. Cap every raw contact count at 3, which is sufficient for the asserted presence of positive excess. There are 1,1,1,23,14,23,14,23,14 signatures in the nine passes, with duplicates across passes allowed. Every one contains excess on the doubled pair XY and at least two different singleton pairs. All tests are exact integers. The move generator is adapted from [Shannon's terminal-coefficient replay](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md); the ordered ceilings and product bound are new. Allow about a minute for the replay.

```js
const orders=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],K=[1,4,16,64,256,1024], pred=u=>(u+2)%3;
const q=r=>[...Array(r).keys()];
const states=q(4**6).map(s=>{
 let c=K.map(k=>Math.floor(s/k)%4);
 let placements=orders.map((O,i)=>O.slice(0,c[i]));
 let moves=[];
 let sing=[];
 for(let i=0;i<6;i++)if(c[i]<3){let u=orders[i][c[i]], v=placements.flatMap((L,j)=>j!==i&&L.includes(pred(u))?[j]:[]);
  moves.push([s+K[i],0,[[i,v]]]);}
 for(let u=0;u<3;u++){
  let V=c.flatMap((x,i)=>x<2&&orders[i][x]===u&&orders[i][x+1]===(u+1)%3?[i]:[]);
  for(let m=1;m<(1<<V.length);m++){
   let I=V.filter((i,j)=>m>>j&1),vs=I.map(i=>[i,placements.flatMap((L,j)=>j===i?[]:[...(L.includes(pred(u))?[j]:[]),...(L.includes(u)?[j]:[])])]);
   moves.push([s+I.reduce((z,i)=>z+2*K[i],0),I.reduce((z,i)=>z|1<<i,0),vs]);
  }
 }
 return moves;
});

const G=[[[1,2],[0,1],[0,2]],[[2,5],[2,3],[3,5]],[[1,5],[1,4],[4,5]]];
const neg=[[0,3],[0,4],[3,4]], k=(i,j)=>6*Math.min(i,j)+Math.max(i,j);
const res=[];
for(let ds=0;ds<8;ds++){
 const keep=[ds&1,1,1,ds&2,ds&4,1].map(Boolean);
 const checked=new Set();
 const start=keep.reduce((s,k,i)=>s+(k?0:3*K[i]),0);

 for(const b of [1,2,5])for(const c of [1,2,5].filter(x=>x!==b))for(let g=0;g<8;g++){
  const f=8-b-c, A=[b,c,f], pair=(i,j)=>i<j?[i,j]:[j,i];
  const S=[pair(b,c),pair(b,f),pair(c,f)], D=S.map(p=>p.join()==="1,2"?0:p.join()==="1,5"?4:3);
  if(D.some((d,i)=>!keep[d]&&(g>>i&1)))continue;
  const cc=S.flatMap((p,i)=>(g>>i&1)?A.slice(i===2?1:0).map(x=>pair(x,D[i])):S.slice(i));
  const ceiling=[...new Map(cc.map(([i,j])=>[k(i,j),[i,j]])).entries()].sort((a,b)=>a[0]-b[0]).map(x=>x[1]);
  const tag=ceiling.join(";");if(checked.has(tag))continue;checked.add(tag);
 
  const floor=neg.filter(([a,b])=>keep[a]&&keep[b]);
  const key=[...ceiling,...floor].map(([a,b])=>k(a,b));
  const slot=new Map(key.map((x,j)=>[x,j]));
  const W=key.map((_,i)=>4**i);
  const want=floor.reduce((s,_,i)=>s+2*W[i+ceiling.length],0);
  const M=Array.from({length:4096},()=>new Set);M[start].add(0);let ctr=0;
  for(let s=start;s<4095;s++){
   if(!M[s].size)continue;
   const moves=states[s].map(([t,_,V])=>[t,V.flatMap(([i,js])=>js.map(j=>slot.get(k(i,j))).filter(z=>z!==undefined))]);
   for(const x of M[s]){ctr++;
    for(const [t,ps] of moves){
      let y=x;
      for(const p of ps){
       if((Math.floor(y/W[p])&3)!==2) y+=W[p];
       else if(p<ceiling.length){y=-1;break;}
      }
      if(y>=0)M[t].add(y);
    }
   }
   M[s].clear();
  }
  const bad=[...M[4095]].filter(x=>Math.floor(x/4**ceiling.length)===Math.floor(want/4**ceiling.length));
  res.push([ds,[b,c,f],g,ctr,M[4095].size,bad.length,ceiling]);
 }
}

const tests=res.filter(z=>z[5]).map(z=>[z[0],z[1],z[2],z[6]]);
if(res.length!==77||tests.length!==9||res.reduce((a,b)=>a+b[3],0)!==16141901)throw Error("ordered ceiling census");
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
const pairId=Array.from({length:6},()=>Array(6).fill(-1));pairs.forEach(([i,j],k)=>pairId[i][j]=pairId[j][i]=k);
const W=pairs.map((p,i)=>4**i);
const pooled=states.map(H=>H.map(([t,_,V])=>[t,V.flatMap(([i,L])=>L.map(j=>pairId[i][j]))]));
const N=[[0,3],[0,4],[3,4]];
const result=[];
for(const [ds,order,g,cp] of tests){
 const keep=[ds&1,1,1,ds&2,ds&4,1].map(Boolean), start=keep.reduce((s,q,i)=>s+(q?0:3*K[i]),0);
 const neg=N.filter(([i,j])=>keep[i]&&keep[j]);
 const ids=[...cp,...neg].map(([i,j])=>pairId[i][j]), U=ids.map((_,i)=>4**i), outs=neg.map((_,i)=>U[cp.length+i]);
 const M=Array.from({length:4096},()=>new Map);
 function jump(x,cs){
   for(const h of cs){const v=(x/U[h]|0)&3;if(v===2){if(h<cp.length)return -1;}else{x+=U[h];}}
   return x;
 }
 const tr=pooled.map(H=>H.map(([t,ps])=>{const active=ps.filter(k=>pairs[k].every(i=>keep[i]));return [t,active,active.map(n=>ids.indexOf(n)).filter(x=>x>=0)];}));
 function tails(s,x){
   if(s===4095)return outs.every(w=>((x/w|0)&3)>=2)?[0]:[];
   if(M[s].has(x))return M[s].get(x);
   const C=new Set();
   for(const [t,ps,cs] of tr[s]){
     const y=jump(x,cs);if(y<0)continue;
     for(let z of tails(t,y)){
       for(let h of ps){if(((z/W[h]|0)&3)!==3)z+=W[h];}
       C.add(z);
     }
   }
   const a=[...C];M[s].set(x,a);return a;
 }
 const sig=tails(start,0).map(z=>pairs.map(([i,j],k)=>keep[i]&&keep[j]?((z/W[k]|0)&3)-2:0));
 result.push({ds,order,g,sig,states:M.reduce((a,b)=>a+b.size,0)});
}

const Y=(p)=>p.join()==="1,2"?0:p.join()==="1,5"?4:3;
const SING=[1,2,5];
const bins=[];
for(const R of result){
 const [u,v,w]=R.order, X=Y([u,v].sort()), Z=Y([u,w].sort());
 for(const c of R.sig){
   if(c.some(x=>x<0)||c[pairId[X][Z]]!==1||
      SING.flatMap((i,k)=>SING.slice(k+1).map(j=>c[pairId[i][j]])).filter(x=>x===1).length<2)
     throw Error(JSON.stringify({R,c}));
 }
 bins.push([R.ds,R.order,R.g,R.sig.length,R.states]);
}
if(bins.map(z=>z[3]).join()!=="1,1,1,23,14,23,14,23,14")throw Error("residual census");
console.log({orderedCeilingCases:res.length,orderedStates:res.reduce((a,b)=>a+b[3],0),residualCases:bins});
```
