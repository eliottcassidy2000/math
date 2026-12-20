# Exact spacer cost for positive cells in a depth-two divisible run

[Neményi's weighted wheel](https://github.com/eliottcassidy2000/math/blob/10d317f25ad76465b96dc1fe7b24c09024b69d32/research/nemenyi-gilbreath-depth-two-sparse-positive-packing.md) gives the maximum number of positive multiples of 3 in one depth-two run allowing zeros. The full **shortest-run frontier** is as follows. H is the ambient cap on positive half-gaps and r is the common residue mod 3 of the first differences. Each entry is the least number of prime sites in an all-prime-admissible template with exactly the indicated number s of positive depth-two cells.

| H, r | s=1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5, 1 | 4 | 5 | 7 | 10 | 12 | 15 | 19 | 24 | — |
| 6, 0 | 4 | 5 | 6 | 8 | 9 | 10 | 12 | 13 | — |
| 6, 1 | 4 | 5 | 6 | 8 | 10 | 14 | 16 | 18 | 25 |

Subtract s+3 to get the sharp number of zeros required. For example the best cap-five eight-score tape needs **13 zeros**, and the cap-six nine-score tape in residue one also needs **13**. But at cap six in residue zero, eight positive cells need only **two** zeros. The minimum is not explained by the ceiling for contiguous positive runs alone.

For actual consecutive odd primes starting above 220 and ending by 20 million, **every score observed in these three rows attains its shortest admissible length**. The observed ranges stop at s=3,3,5 respectively, so this is not evidence that larger scores are realized. Some first shortest windows (in score order) are:
```
5,1: 277–293 (4 sites), 2137–2161 (5), 10301–10337 (7);
6,0: 1493–1523 (4), 7817–7853 (5), 128431–128473 (6);
6,1: 277–293 (4), 619–647 (5), 220861–220897 (6),
     2352641–2352689 (8), 2352619–2352689 (10).
```

## Exact algorithm

Use the same prime wheel through 19 and its connected components under steps at most H. A local state consists of the current site, last half-gap, last first difference, and positive score still required. A candidate edge changes the half-gap, determines the next first difference, and is retained iff the first differences agree modulo 3. Decrement the required score only when the difference is changed. The finite directed acyclic program now minimizes sites, stopping as soon as the score is reached. Trimming a prefix or suffix that does not earn a score cannot improve this minimum.

For a given wheel component, an invalid shortest candidate fills every residue at some additional odd prime p. Any all-prime-admissible competitor must omit a class at p, so branch over all such deletions and recompute the shortest candidate in each resulting component. A found valid witness is an upper bound on the minimum; branches whose current optimum is not better can be discarded. Translation and reflection preserve every residue-omission test as well as the absolute-difference scores. This gives the joint length–score frontier, not a claim of existence among consecutive primes. The difference between shortest valid site count and total span is intentional.

## Replay

```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),C=new Uint8Array(W);for(const p of P)for(let x=0;x<W;x+=p)C[x]=1;
const U=[];for(let i=0;i<W;i++)if(!C[i])U.push(i);
function pieces(A,h){let out=[],L=[];for(const v of A){if(L.length&&v-L.at(-1)>h){out.push(L);L=[]}L.push(v)}if(L.length)out.push(L);return out;}
function runs(h){const a=U.findIndex((x,i)=>i>0&&x-U[i-1]>h);if(a<0)throw Error("no cut");
 const seq=U.slice(a).concat(U.slice(0,a).map(x=>x+W)), blocks=new Map;
 for(const L of pieces(seq,h)){const a=L.map(x=>x-L[0]),b=L.map((_,i)=>L.at(-1)-L.at(-1-i)),f=a.join(),g=b.join();
 blocks.set(f<g?f:g,f<g?a:b);}
 return [...blocks.values()].sort((a,b)=>b.length-a.length);}
function minima(h,r,max){
 const bases=runs(h), L=bases[0].length,more=[];
 for(let p=23;p<=L;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))more.push(p);
 const answer=[];
 for(let target=1;target<=max;target++){
 let winning=null,nodes=0;
 const shortest=A=>{
  const M=A.map(()=>new Map());
  function go(i,g,d,k){
   if(!k)return [A[i]];
   if(A.length-i<=k)return null;
   const key=(((k*16+g)*16)+d+1);
   if(M[i].has(key))return M[i].get(key);
   let best=null;for(let j=i+1;j<A.length&&A[j]-A[i]<=h;j++){
    const h1=A[j]-A[i],d1=g?Math.abs(h1-g):-1;if(d1>=0&&d1%3!==r)continue;
    let q=go(j,h1,d1,k-(d>=0&&d1!==d?1:0));
    if(q&&(!best||q.length+1<best.length))best=[A[i],...q];
   }
   M[i].set(key,best);return best;
  }
  let best=null;
  for(let i=0;i<A.length;i++){const z=go(i,0,-1,target);if(z&&(!best||z.length<best.length))best=z;}
  return best;
 };
 const set=new Set;
 function search(A){
  if(A.length<target+3)return;
  const u=A.map(x=>x-A[0]),v=A.map((_,i)=>A.at(-1)-A[A.length-1-i]);
  const x=u.join(),y=v.join(),key=x<y?x:y;if(set.has(key))return;set.add(key);
  nodes++;
  const z=shortest(A);
  if(!z||(winning&&z.length>=winning.length))return;
  for(const p of more){if(p>z.length)break;if(new Set(z.map(x=>x%p)).size<p)continue;
   for(let c=0;c<p;c++)for(const B of pieces(A.filter(x=>x%p!==c),h))search(B);return;
  }
  winning=z;
 }
 for(const A of bases){if(winning&&winning.length===target+3)break;search(A);}
 if(!winning)throw Error([h,r,target]);
 const g=winning.slice(1).map((x,i)=>x-winning[i]),d=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
 if(d.some(x=>x%3!==r)||d.slice(1).filter((x,i)=>x!==d[i]).length!==target)throw Error("score");
 answer.push([target,winning.length,winning.length-target-3,nodes,g]);
 }
 return {h,r,answer};
}
for(const [H,r,S,expected] of [
 [5,1,8,"4,5,7,10,12,15,19,24"],
 [6,0,8,"4,5,6,8,9,10,12,13"],
 [6,1,9,"4,5,6,8,10,14,16,18,25"]
]){
 const u=minima(H,r,S).answer;
 if(u.map(x=>x[1]).join()!==expected)throw Error([H,r,u]);
 for(const [,n,, ,g] of u){
  let x=0,offset=[0];for(const a of g)offset.push(x+=2*a);
  if(offset.length!==n)throw Error(n);
  for(let p=2;p<=n;p++){
   let prime=true;for(let j=2;j*j<=p;j++)if(p%j===0)prime=false;
   if(prime&&new Set(offset.map(x=>x%p)).size===p)throw Error(p);
  }
 }
}
function observed(N){
 const S=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!S[p])for(let j=p*p;j<=N;j+=p)S[j]=1;
 const out=Array.from({length:2},()=>Array.from({length:3},()=>[])),prev=Array.from({length:2},()=>Array.from({length:3},()=>[])), buf=new Uint32Array(512);
 let t=-1,g=-1,d=-1,last=0;
 for(let p=3;p<=N;p+=2)if(!S[p]){
  t++;buf[t%512]=p;const h=(p-last)/2,dd=Math.abs(h-g),D=Math.abs(dd-d);
  for(let H=5;H<=6;H++)for(let r=0;r<3;r++){
   const q=prev[H-5][r],res=out[H-5][r];
   if(t<3||buf[(t-3)%512]<=220||h>H||g>H||buf[(t-2)%512]-buf[(t-3)%512]>2*H||D%3||dd%3!==r){q.length=0;continue;}
   if(D){q.push(t);for(let score=1;score<=q.length;score++){
    const a=q[q.length-score]-3,len=t-a+1,s=buf[a%512];
    if(!res[score-1]||len<res[score-1][0])res[score-1]=[len,s,p];
   }}
  }
  d=dd;g=h;last=p;
 }
 return out;
}
const v=observed(20000000);
if(JSON.stringify([v[0][1],v[1][0],v[1][1]].map(q=>q.map(x=>x[0])))!=="[[4,5,7],[4,5,6],[4,5,6,8,10]]")throw Error(v);
```

Compare the [positive-only depth-two frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/26d5cb9c8d00ae99f14fefa086e079f09f9086c6/abstract-concepts/gilbreath-positive-depth-two-mod-three-wheel.md) and [higher-depth contiguous runs](https://github.com/eliottcassidy2000/math/blob/0d9f54c4597b615d809e093a03ce261601b8311f/research/littlewood-gilbreath-positive-three-runs-deep-capped.md). This isolates an extra obstruction from spacing and prime eligibility, not a proof of the prime-2 wall.
