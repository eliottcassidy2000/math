# Exact fixed-start one-erasure periods for an arbitrary waiver budget

With one erased report and up to b unresolved skipped addresses, a fixed-window guard has a simple exact product optimizer for every b. This extends the [one-waiver case](https://github.com/eliottcassidy2000/math/blob/ed52c6498c83b56a7a8d7e78bdedc31320ba3574/research/weil-gilbreath-minimum-guard-period-one-waiver.md). On the actual cap-seven nine-run beginning at 591,027,781,433, the cheapest bank still pre-waives nothing for b=2 or 3. At b=4 the cheapest bank first starts with an uncovered hole, +6. At b=6 it pre-waives +6,+20,+96 and uses only 16 reporters through 127. In all six windows tested this phase change occurs at b=3, 4 or 5.

## Exact rule

The worst number of unresolved holes is U+max singleton bucket size: U denotes holes already uncovered, and a bucket groups the holes that have a given prime as their sole report. Let b be the limit. Enumerate subsets S of primes that occur at more than one hole. Every other available prime is private to its one hole, so once S is fixed the only cross-hole constraints are the named singleton buckets.

For each choice of U≤b put h=b−U. A hole with no selected shared reporter must receive either no private report (one of the U pre-waivers) or its cheapest one if h>0, cheapest two if h=0. First waive those unable to buy this local allotment, then fill the remaining waiver slots with the largest avoided private products. In each bucket of holes having the same sole shared reporter, omit backups for up to h holes: first the ones lacking a private option and then those with the largest cheapest backup. Other holes buy their cheapest backup. Holes with at least two shared reports need nothing. A private singleton is a bucket of size one, independent from every other bucket. Thus the greedy rules are **conditionally exact**: they optimize independently within the named buckets once the shared choice and U are fixed. Taking the cheapest result over both choices gives the global minimum.

The cost is the named period, twice the product of the chosen odd primes. This is not the same objective as minimizing the maximal prime, the report count, or statistical inverse noise. The [two-name trusted-stage square obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/f1a2cdb4f254b94c06ac71d4119098430daf3093/abstract-concepts/gilbreath-two-name-trusted-stage-pair-erasure-sharp.md) is a parallel example of combining named information before erasure; [the same-cutoff edge ledger](https://github.com/eliottcassidy2000/math/blob/52224a717d918b9cae744a9906c495d09de8c153/research/weil-gilbreath-two-erasure-fixed-start-edge-frontiers.md) shows why this simple bucket sort need not handle *two* erasures. The [atlas matched-cut distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) applies here as the need to condition on one common S, not combine different optimal local choices. None of these optimization results generates new consecutive-prime occurrences.

| Start | First b where a pre-waiver is optimal | Number of reports in the min-product banks, b=0…12 |
|---:|---:|---|
| 456792191 | 4 | 34, 22, 19, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8 |
| 4771759919 | 5 | 35, 24, 19, 17, 15, 14, 12, 11, 10, 9, 8, 7, 6 |
| 591027781433 | 4 | 39, 26, 22, 19, 18, 17, 16, 14, 13, 12, 11, 10, 9 |
| 1311466727 | 4 | 30, 20, 17, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6 |
| 5658477233 | 3 | 26, 17, 14, 13, 11, 10, 9, 8, 7, 6, 5, 4, 4 |
| 4034348767 | 3 | 26, 16, 13, 12, 11, 10, 9, 8, 7, 6, 5, 5, 4 |

## Replay

The exact finite windows are checked by trial division. As a separate optimization check, a deterministic toy census compares the greedy solution with every report subset on 80 small abstract incidence boards.

```js
const product=L=>L.reduce((v,p)=>v*BigInt(p),1n);
function optimize(Q,H,K){
 const P=[...new Set(Q.flat())].sort((a,b)=>a-b),S=P.filter(p=>Q.filter(L=>L.includes(p)).length>1), A=Q.map(L=>L.filter(p=>!S.includes(p)));
 const best=Array(K+1).fill(null);
 for(let mask=0;mask<2**S.length;mask++){
  const bank=S.filter((_,i)=>mask>>i&1);
  const J=Q.map(L=>L.filter(p=>bank.includes(p)));
  const group=new Map(),zero=[];
  for(let j=0;j<Q.length;j++){
   if(!J[j].length)zero.push(j);
   else if(J[j].length===1){let p=J[j][0];if(!group.has(p))group.set(p,[]);group.get(p).push(j);}
  }
  for(const L of group.values())L.sort((i,j)=>(A[j][0]??Infinity)-(A[i][0]??Infinity)||i-j);
  for(let b=0;b<=K;b++)for(let u=0;u<=Math.min(b,zero.length);u++){
   const h=b-u,d=h?1:2;
   const opt=zero.map(i=>({i,v:A[i].length<d?null:product(A[i].slice(0,d))}));
   opt.sort((i,j)=>i.v==null?(j.v==null?0:-1):j.v==null?1:i.v>j.v?-1:i.v<j.v?1:0);
   if(opt.slice(u).some(x=>x.v==null))continue;
   let C=[...bank];for(const {i} of opt.slice(u))C.push(...A[i].slice(0,d));
   let ok=true;for(const L of group.values())for(const i of L.slice(h))if(!A[i].length)ok=false;else C.push(A[i][0]);
   if(!ok)continue;
   const v=2n*product(C);if(!best[b]||v<best[b].v){
    const U=Q.map(L=>L.filter(p=>C.includes(p)));const covered=U.filter(l=>l.length===0).length;
    let m=0;for(const p of C)m=Math.max(m,U.filter(l=>l.length===1&&l[0]===p).length);
    if(covered!==u||covered+m>b)throw Error("waiver");
    best[b]={v,C:C.sort((a,b)=>a-b),holes:opt.slice(0,u).map(x=>H[x.i]).sort((a,b)=>a-b),worst:covered+m};
   }
  }
 }
 return best.map(b=>b&&({product:String(b.v),size:b.C.length,cut:b.C.at(-1)||1,holes:b.holes,bank:b.C,worst:b.worst}));
}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,result:optimize(Q,H,12)};
}
const expected=[[456792191,4,34,22,19,17,16,15,14,13,12,11,10,9,8],[4771759919,5,35,24,19,17,15,14,12,11,10,9,8,7,6],[591027781433,4,39,26,22,19,18,17,16,14,13,12,11,10,9],[1311466727,4,30,20,17,15,14,13,12,11,10,9,8,7,6],[5658477233,3,26,17,14,13,11,10,9,8,7,6,5,4,4],[4034348767,3,26,16,13,12,11,10,9,8,7,6,5,5,4]];
const R=A.map(x=>frontier(...x));
const K=R.map(r=>[r.n,r.result.findIndex(x=>x.holes.length),...r.result.map(x=>x.size)]);
if(JSON.stringify(K)!==JSON.stringify(expected)||
   String(R[2].result[6].holes)!=="6,20,96"||R[2].result[6].cut!==127)throw Error("frontier");
let seed=17;
const rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed>>>16};
for(let trial=0;trial<80;trial++){
 const P=[3,5,7,11,13,17,19],H=[0,1,2,3,4,5],Q=H.map(()=>P.filter(()=>rand()%3===0));
 const T=Array(7).fill(null),G=optimize(Q,H,6);
 for(let m=0;m<128;m++){
  let B=P.filter((_,i)=>m>>i&1),v=2n*product(B),X=Q.map(L=>L.filter(p=>B.includes(p)));
  let worst=Math.max(X.filter(L=>!L.length).length,...B.map(p=>X.filter(L=>L.every(q=>q===p)).length));
  for(let b=worst;b<=6;b++)if(T[b]==null||v<T[b])T[b]=v;
 }
 if(String(T)!==String(G.map(x=>x?.product??null)))throw Error("toy replay");
}
console.log(JSON.stringify(R));
```
