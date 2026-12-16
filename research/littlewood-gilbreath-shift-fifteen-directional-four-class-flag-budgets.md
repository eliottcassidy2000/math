# False alarms and hidden losses have different feedback prices on the pinned CRT profiles

The [two-error reserve frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) has eleven count profiles through 562 reserves, for four losses and four fixed CRT completions. Keep those same profiles. Give the adversary separate caps a on **false loss alarms** (0→1) and b on **hidden losses** (1→0), plus e located missing reports. For a+b=2, optimizing the readout and choosing among those profiles gives:

| Reserve primes | Located missing reports | Adaptive: two hidden losses | Adaptive: one each | Adaptive: two false alarms | Fixed, all three cases |
|---:|---:|---:|---:|---:|---:|
| 561 | 0 | 6 | 5 | **4** | 6 |
| 561 | 1 | 12 | 10 | **8** | 13 |
| 562 | 0 | 3 | 3 | 3 | 3 |
| 562 | 1 | 6 | 6 | 6 | 7 |

The two 561-prime profiles (zero-based rows 0 and 5 in the replay) tie at every adaptive entry and both have fixed cost 13 with a marked erasure. Fixed cost 12 occurs on rows 1 and 6, which each use 562 reserves. These are exact **on the already optimized symmetric-two-error profiles**. No global storage lower bound for directional faults follows; additional profiles excluded by the symmetric problem could become viable. The outcome is a surviving CRT class, not the hidden set of actual losses.

## Why the fixed costs forget direction and feedback does not

For every one of the eleven profiles, minimal collections of loss worlds that kill all four classes are pairs, as in the [pair-obstruction census](https://github.com/eliottcassidy2000/math/blob/f09fa736d89b7aac0a000ef5711b6aadc89be1d0/research/littlewood-gilbreath-shift-fifteen-pairwise-flag-conflict-census.md). At a prefix let worlds i,j have remaining allowances (a_i,b_i) and (a_j,b_j). On a query where i gives 0 and j gives 1, a common report can use a false alarm of i or a hidden loss of j; it has allowance a_i+b_j. On the opposite direction the allowance is b_i+a_j. If x,y count the available differing positions of those directions, a common report exists exactly when
```
max(0,x−a_i−b_j) + max(0,y−b_i−a_j) ≤ e_remaining.
```
Indeed the two directions use disjoint fault registers and each excess position must be erased. On common coordinates choose the common truthful bit. Initially both directional allowances are a+b, so a fixed menu cannot tell the budgets apart. On an adaptive prefix the registers have been debited differently, even though the total initial budget was the same.

The replay computes the exact feedback optimum by keeping the two remaining allowances per live world. After a zero or one, debit the appropriate register and delete a world with negative budget; after a located missing report only the common erasure allowance changes. A node is safe exactly when the union of killed classes of the live worlds is not all four. Constant flags are irrelevant in the worst case. The directed pair inequality prunes a branch only if even its remaining flag stocks and total depth could not separate a conflict. The fixed replay enumerates labelled-column multiplicities with the exact inequality above. This is the asymmetric counterpart of the [shared-core sunflower law](https://github.com/eliottcassidy2000/math/blob/9b13000f3f3e244cea6468b65533acb73bfaab04/research/sunflower-directional-false-flags-and-located-erasures-exact-cost.md), here on actual pinned CRT profiles with several overlapping conflict edges.

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);

const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));

function model(a){
 const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)].sort((u,v)=>u-v)).filter(S=>S.length<=4));
 const worlds=[...new Map(supp.flat().map(S=>[S.join(),S])).values()];
 const fail=worlds.map(S=>supp.reduce((b,ss,i)=>b|(ss.some(T=>T.join()===S.join())?1<<i:0),0));
 const labels=[...new Set(worlds.flat())].sort((a,b)=>a-b),all=(1<<worlds.length)-1,G=new Map();
 for(const q of labels){const mask=worlds.reduce((m,S,i)=>m|(S.includes(q)?1<<i:0),0);if(mask===all||mask===0)continue;if(!G.has(mask))G.set(mask,[]);G.get(mask).push(q);}
 return {worlds,fail,groups:[...G],all};
}

const profiles=[[1,0,2,2,3,3,4,4,4,2],[1,0,2,2,3,3,4,4,4,3],[1,0,2,2,3,4,4,4,4,2],[1,0,2,2,4,3,4,4,4,2],[1,0,3,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,3],[2,0,2,1,3,4,4,4,4,2],[2,0,2,1,4,3,4,4,4,2],[2,0,2,2,3,3,4,4,4,2],[2,0,3,1,3,3,4,4,4,2]];
function directional(m,a,b,e,limit,omit=[]){
 const {worlds,fail,groups}=m, n=worlds.length,S=groups.map(([v,L])=>L.filter(q=>!omit.includes(q)).length), C=Array.from({length:1<<n},(_,s)=>fail.reduce((b,v,i)=>b|(s>>i&1?v:0),0));
 const bad=[]; for(let s=1;s<C.length;s++)if(C[s]===15&&fail.every((_,i)=>!(s>>i&1)||C[s^(1<<i)]!==15)){
  const q=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);if(q.length!==2)throw Error("nonpair");bad.push(q);}
 const dirs=bad.map(([i,j])=>[0,1].map(f=>groups.map(([q],k)=>((q>>i&1)===f&&(q>>j&1)===1-f)?k:-1).filter(k=>k>=0)));
 const cache=new Map(),alive=R=>R.reduce((v,x,i)=>v|(x?1<<i:0),0), F=groups.map(g=>g[0]);
 function go(R,stock,d,u){
  const l=alive(R);if(C[l]!==15)return true;if(!d)return false;
  const key=R.map(i=>i?i.join(''):'-').join(',')+';'+stock.join('')+';'+d+';'+u;
  if(cache.has(key))return cache.get(key);
  for(let k=0;k<bad.length;k++){
   const [i,j]=bad[k],I=R[i],J=R[j];if(!I||!J)continue;
   const x=Math.min(d,dirs[k][0].reduce((s,g)=>s+stock[g],0)),y=Math.min(d,dirs[k][1].reduce((s,g)=>s+stock[g],0));
   if(Math.max(0,x-I[0]-J[1])+Math.max(0,y-I[1]-J[0])<=u){cache.set(key,false);return false;}
  }
  const drop=(R,g,x)=>R.map((r,i)=>{if(!r)return null;const t=F[g]>>i&1;if(t===x)return r;
   const [a,b]=r;return t?(b?[a,b-1]:null):(a?[a-1,b]:null);});
  for(let g=0;g<stock.length;g++)if(stock[g]&&(l&F[g])&&(l&~F[g])){
    stock[g]--;const ok=go(drop(R,g,0),stock,d-1,u)&&go(drop(R,g,1),stock,d-1,u)&&(!u||go(R,stock,d-1,u-1));
    stock[g]++;if(ok){cache.set(key,true);return true;}
  }
  cache.set(key,false);return false;
 }
 return go(Array.from({length:n},()=>[a,b]),S,limit,e);
}function ff(m,e){
 const {fail,groups}=m,S=groups.map(r=>r[1].length),bad=[];
 for(let i=0;i<fail.length;i++)for(let j=0;j<i;j++)if((fail[i]|fail[j])===15)bad.push([i,j]);
 const H=bad.map(([i,j])=>[0,1].map(f=>groups.map(([z],k)=>(z>>i&1)===f&&(z>>j&1)===1-f?k:-1).filter(x=>x>=0)));
 const Z=Array(S.length).fill(0);
 let best=Infinity;function go(i,t){if(t>=best)return;if(i===Z.length){if(H.every(h=>h.reduce((s,q)=>s+Math.max(0,q.reduce((v,k)=>v+Z[k],0)-2),0)>e))best=t;return;}
 for(let k=0;k<=S[i];k++){Z[i]=k;go(i+1,t+k);}
 }go(0,0);return Number.isFinite(best)?best:null;
}
const expect=[[6,5,4,12,10,8,6,13],[6,5,4,12,10,8,6,12],[5,5,4,9,8,7,6,10],[3,3,3,9,8,7,3,9],[3,3,3,10,8,7,3,10],[6,5,4,12,10,8,6,13],[6,5,4,12,10,8,6,12],[3,3,3,6,6,6,3,7],[3,3,3,9,8,7,3,9],[5,5,4,9,8,7,6,10],[6,5,4,9,8,7,6,10]];
for(const [i,a] of profiles.entries()){
 const M=model(a),row=[];
 for(let e=0;e<=1;e++)for(let j=0;j<=2;j++){
   const max=M.groups.reduce((s,g)=>s+g[1].length,0);
   let t=0;while(t<=max&&!directional(M,j,2-j,e,t))t++;
   row.push(t<=max?t:null);
 }
 row.push(ff(M,0),ff(M,1));
 if(row.join()!==expect[i].join())throw Error([i,row]);
}
```
