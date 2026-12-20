# Odd cap-nine wheel: exact bounds through 53 and 59

Extend [the through-47 wheel](https://github.com/eliottcassidy2000/math/blob/34579b07a0be48c24a2fad4557c2d9543aac14ed/research/hadamard-gilbreath-odd-cap-nine-wheel-through-47.md) by the next two primes. The exact successive maximum numbers of gaps in {2,6,10,14,18} are **272, 270, 268** through 47, 53, 59. The through-59 value thus bounds all actual runs beginning above 59; a direct small-start check handles the rest. This does not show an admissible or prime run of length 268.

| Primes added after 13 | Maximizing tuple (forbidden half-index residues) | Traceback start | Half span |
|---|---|---:|---:|
| through 53 | (8,8,6,9,26,33,29,25,27,17) |7601|1408|
| through 53 | (12,15,12,12,15,33,20,25,41,51) |6005|1408|
| through 59 | (8,8,6,9,16,16,29,30,27,17,57) |7599|1410|
| through 59 | (12,15,12,12,25,13,20,20,41,51,30) |6005|1410|

Neither through-53 maximizer descends from a through-47 maximizer (the 31-slot changes). Neither through-59 maximizer descends from a through-53 maximizer (31, 37 and 43 change). In fact the tracked endpoint span *widens* from 1408 to 1410 half-units as the best path loses two steps. An exact longest-path height, not a preferred earlier maximizer, is the comparison that transports across each wheel.

The [13-wheel barrier and prefix height proof](https://github.com/eliottcassidy2000/math/blob/316974f3bb809ebff363acf234dcef4dd0b203f6/research/shannon-gilbreath-cap-nine-wheel-37-ceiling-287.md) are unchanged: the period is 15015, the fixed cut follows nine blocked sites, and each prime only deletes vertices. The two through-47 maximizers seed a lower bound via greedy completion, **not** a restriction of the search. Search all prefixes whose heights at least tie the incumbent. Every omitted phase is below a certified upper bound. Starts at most 59 need only be checked through 59+269·18, because a violating run has a violating 269-gap prefix in that interval.

```js
const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}
const A=[];
for(let a=0;a<17;a++)for(let b=0;b<19;b++)for(let c=0;c<23;c++){
 const R=[a,b,c];A.push({R,...scan(R)});
}
A.sort((a,b)=>b.max-a.max);
if(A[0].max!==367)throw Error("base");
const cache=new Map();
function children(R){
 const key=R.join(',');if(cache.has(key))return cache.get(key);
 let a=[];for(let j=0;j<Q[R.length];j++){let r=[...R,j];a.push({R:r,...scan(r)});}
 a.sort((a,b)=>b.max-a.max);cache.set(key,a);return a;
}
for(let depth=10;depth<=11;depth++){
 let best=0,winners=[],tested=Array(depth).fill(0);
 for(const seed of [[8,8,6,9,27,33,29,25,27],[12,15,12,12,14,33,20,25,41]]){
 let rr=seed;while(rr.length<depth){rr=children(rr)[0].R;}best=Math.max(best,scan(rr).max);
 }
 function walk(list){
  for(const z of list){
   if(z.max<best)break;
   const k=z.R.length;tested[k-1]++;
   if(k===depth){
    if(z.max>best){best=z.max;winners=[];}
    const {end}=scan(z.R);let p=end,w=[];
    while(D[p]>0){
     let g=G.find(g=>p>=g&&D[p-g]===D[p]-1);w.push(g);p-=g;
    }
    winners.push({R:z.R,max:best,start:p+cut,span:end-p,word:w.reverse().join("")});
   }else walk(children(z.R));
  }
 }
 walk(A);
 
 if(best!==(depth===10?270:268)||winners.length!==2)throw Error("ceiling"); console.log(Q[depth-1],best,winners,tested);text({p:Q[depth-1],best,winners:winners.map(({word,...v})=>v),tested});
}

const B=59+269*18,G0=new Set([2,6,10,14,18]);let prev=2,L=0,start=0,bestSmall=0;
for(let p=3;p<=B;p++){
 let prime=true;for(let x=2;x*x<=p;x++)if(p%x===0){prime=false;break;}
 if(!prime)continue;
 if(G0.has(p-prev)){if(!L)start=prev;L++;if(start<=59)bestSmall=Math.max(bestSmall,L);}else L=0;
 prev=p;
}
if(bestSmall!==4)throw Error("small-start check");
```
