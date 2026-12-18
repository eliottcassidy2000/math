# Global joint-prime hub banks at four, five, and six returns

Continue the [depth 1–3 census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) for the cap-291 hub, with 108 named return words of 180 half-gaps and equal advance 60060. The bank is selected separately at each depth: include precisely the new primes individually permitting that many returns at some phase.

| Returns | Individually permissive new primes through 180m+1 | Joint survivors | Position projection sizes |
|---:|---:|---:|---|
| 4 | 95 | 83,506 | 8,36,32,38 |
| 5 | 115 | 164,224 | 32,27,36,12,16 |
| 6 | 137 | 0 | all empty |

The first two survivor sets are not rectangles. At depth six the full bank still permits 2,376 length-two prefixes when the per-prime start must have at least six individually nonempty slots; it admits no length-three prefix with that restriction. This is not the depth-three full bank.

The individually permissive pair **199 and 223** jointly permits exactly five returns at most. One attaining witness is (1,0,72,0,0) in the established zero-based word IDs, with start phases (148,3). Compare the pairs (199,193) and (193,223), each of which jointly permits six. The two-prime calculation scans all pq start pairs via the unit common advance, taking the longest circular run of nonempty word-mask intersections. We do not claim the obstructing pair is unique.

In the full bank, each prime starts with the set of phases allowing an individually nonempty m-slot window. A prefix DFS intersects each prime's phase mask with its allowable mask for the named next word and position; it rejects precisely when a mask empties. Larger primes than 180m+1 are automatic, since there are at most that many distinct endpoints. This computes the exact projection without an independence assumption.

## Replay

Generate the named ordered offset arrays O from the [five-block factorization](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), concatenating the blocks by the Cartesian product as in the depth 1–3 replay. Then run:

```js
function hub(M){
 const P=[];for(let p=2;p<=180*M+1;p++)if(P.every(x=>p%x))P.push(p);
 const A=[];
 for(const p of P.filter(p=>p>13)){
 const ok=Array.from({length:p},()=>Array(108).fill(true));
 for(let w=0;w<108;w++)for(const o of O[w])ok[(p-o%p)%p][w]=false;
 const N=ok.map(row=>row.filter(Boolean).length);
 const R=Array.from({length:p},(_,i)=>i).filter(r=>Array.from({length:M},(_,j)=>N[(r+60060*j)%p]).every(Boolean));
 if(!R.length)continue;
 const F=Array.from({length:M},()=>Array(108).fill(0n));
 let weight=0,bit=1n;
 for(const r of R){let n=1;for(let j=0;j<M;j++){let pos=(r+60060*j)%p;n*=N[pos];for(let w=0;w<108;w++)if(ok[pos][w])F[j][w]|=bit;}weight+=n;bit<<=1n;}
 A.push({p,F,weight,full:bit-1n});
 }
 A.sort((x,y)=>x.weight-y.weight||x.p-y.p);
 function count(B,storeN=false){
  let num=0,seen=Array(M+1).fill(0),hist=Array.from({length:M},()=>Array(108).fill(0)),seq=Array(M).fill(0),rect=Array.from({length:M},()=>new Set);
  const init=B.map(r=>r.full);
  const scratch=Array.from({length:M+1},()=>Array(B.length).fill(0n));scratch[0]=init;
  function go(j){seen[j]++;if(j===M){num++;if(storeN)for(let i=0;i<M;i++){hist[i][seq[i]]++;rect[i].add(seq[i]);}return;}
   word:for(let w=0;w<108;w++){for(let t=0;t<B.length;t++){
    const q=scratch[j][t]&B[t].F[j][w];if(!q)continue word;scratch[j+1][t]=q;
   }seq[j]=w;go(j+1);}
  }
  go(0);return {num,seen,hist:storeN?hist:undefined,rect:storeN?rect.map(r=>r.size):undefined};
 }
 return {A,count};
}
for(const [m,p,num,rect] of [[4,95,83506,[8,36,32,38]],[5,115,164224,[32,27,36,12,16]],[6,137,0,[0,0,0,0,0,0]]]){
 const {A,count}=hub(m),r=count(A,true);
 if(A.length!==p||r.num!==num||r.rect.join()!==rect.join())throw Error('frontier');
 if(m===6&&r.seen.join()!=='1,72,2376,0,0,0,0')throw Error('prefix');
}
function pair(p,q){
 const masks=p=>Array.from({length:p},(_,r)=>O.reduce((a,w,i)=>w.every(o=>(r+o)%p)?a|(1n<<BigInt(i)):a,0n));
 const A=masks(p),B=masks(q),n=p*q;
 const row=Array.from({length:n},(_,i)=>A[(i*60060)%p]&B[(i*60060)%q]);
 if(row.every(Boolean))throw Error('pair cycle');
 let best=0;for(let i=0,len=0;i<2*n;i++){len=row[i%n]?len+1:0;best=Math.max(best,len);}
 return best;
}
if(pair(199,223)!==5||pair(199,193)!==6||pair(193,223)!==6)throw Error('pair frontiers');
```

The at-depth permissive bank is a conditional sieve object, not a claim of consecutive-prime witnesses: a prime excluded for having no individually permissible m-return phase already obstructs that fixed hub rail at depth m. This says nothing about the leading Gilbreath boundary.
