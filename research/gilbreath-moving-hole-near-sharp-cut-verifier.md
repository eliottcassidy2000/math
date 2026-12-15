# Moving-hole certificates just above the sharp site bound

In the [many-hole owner model](https://github.com/eliottcassidy2000/each-problem/blob/5e025db9d09954a8e725e8d75fa95b519900e71d/gilbreath/moving-hole-many-hole-mincut-certificates.md), both endpoints have H=c+h holes, with c common and h exclusive on each side. For k>=3 switches and target t>H, take a proposed bank with c+2h+k(t-H)+s sites. A visible site with old and new owner sets A and B contributes 1 exactly if A is contained in S and B misses S, where S is the set of activated switches.

**The bank has at most 2s exceptional sites if it passes the singleton and co-singleton tests.** A site is exceptional if either endpoint has more than one owner, or if it has nonempty overlapping old and new owners (a never-visible site). Apart from exceptions, the whole bank is an ordinary directed cut plus a constant. The bound 2s is tight even among valid banks. Consequently for fixed excess s the full bank can be checked in polynomial time without scanning 2^k mixtures. If owner sets have uniformly bounded total cardinality b, the test costs at most 2(k-1)(b+1)^(2s) min-cuts.

## Two-layer accounting, including omitted endpoint holes

Let c', x, y count common, old-exclusive and new-exclusive holes retained, with N other sites. Ideal singleton total is kc'+(k-1)x+y+N, ideal co-singleton total is kc'+x+(k-1)y+N. Every exceptional site loses at least one unit from the sum of these two ideals. For example, an interior site with two old owners cannot contribute to any singleton. Shared owners prevent contribution to either layer. For an exclusive hole with two or more owners at the other endpoint, the corresponding full-side contribution also drops.

Let w be the total of all lost units from the ideals. Since the actual two layer totals are both at least kt, direct subtraction gives
```
#exceptional <= w <= 2s - 2(k-1)(c-c') - (k-2)(2h-x-y).
```
Thus missing an endpoint site consumes some of the same budget. If the singleton/co-singleton tests fail, the proposed bank is already refuted.

## Cut verification with a bounded number of non-cut terms

A single old owner i and a single distinct new owner j give the outgoing-cut arrow i→j. A one-owner exclusive site gives a terminal arrow. A shared hole gives a constant. A site with overlapping owners is identically zero and may be removed after the loss check. For every other exceptional site branch into (i) all its visibility literals enforced, paying one, or (ii) one chosen literal violated, paying zero. Multiple branches describing the same mixture cause no problem for a minimum. Each branch leaves only ordinary min-cuts with prescribed source/sink sides. Force one coordinate to differ from a fixed pivot in either direction to exclude the two endpoints, using 2(k-1) cuts. There are at most 2(k-1)(k+1)^(2s) cut calls without the bounded-owner assumption. This is polynomial for fixed s, not claimed fixed-parameter tractable in s without a bound on owners.

## Equality in the defect bound

Start with s or more chosen arrow copies in a sharp bank (increase t-H if needed). At each chosen arrow i→j take a third distinct switch z. Split the old visibility event into its z-in-S and z-outside-S halves:
```
({i},{j})  ->  ({i,z},{j}) and ({i},{j,z}).
```
Exactly one half contributes whenever the original arrow did. Thus the entire observed hole function, not just its minimum, stays unchanged. Each substitution creates two exceptional sites for one extra bank site. This is the Boolean operation from the [labeled tournament edit cube](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/tournament-edit-cube/archive-notes.md) applied to a single transfer: separate the two readings only where an extra coordinate enters. It does not identify two abstract owner banks as realizable by the same prime residues.

The exact replay compares the cut compiler to every mixture on 640 small banks, and verifies the transfer splitting identity on 1,016 further mixtures. This concerns finite site-bank validation, not consecutive-prime existence.

```js

function visible(a,b,S){return (a&S)===a && !(b&S);}
function brute(k,sites){
 let v=1e9;for(let S=1;S<(1<<k)-1;S++)v=Math.min(v,sites.filter(([a,b])=>visible(a,b,S)).length);return v;
}
function flow(C,s,t){
 let val=0;const n=C.length;
 while(true){
  const P=Array(n).fill(-1),Q=[s];P[s]=s;
  for(let j=0;j<Q.length&&P[t]<0;j++)for(let i=0;i<n;i++)if(P[i]<0&&C[Q[j]][i]>0){P[i]=Q[j];Q.push(i);}
  if(P[t]<0)return val;
  let x=1e9;for(let i=t;i!==s;i=P[i])x=Math.min(x,C[P[i]][i]);
  for(let i=t;i!==s;i=P[i]){C[P[i]][i]-=x;C[i][P[i]]+=x;}
  val+=x;
 }
}
function byCuts(k,sites){
 const N=k+2,s=k,t=k+1,infty=sites.length+1,unusual=[],core=Array.from({length:N},()=>Array(N).fill(0));
 const one=x=>!x||!(x&(x-1)), idx=x=>31-Math.clz32(x);
 let constant=0,answer=1e9;
 for(const [a,b] of sites){
  if(a&b)continue;
  if(!a&&!b){constant++;continue;}
  if(one(a)&&one(b))core[a?idx(a):s][b?idx(b):t]++;
  else unusual.push([a,b]);
 }
 function branch(j,Y,Z,pay){
  if(Y&Z)return;
  if(j===unusual.length){
   for(let i=1;i<k;i++)for(const dir of [0,1]){
    const a=Y|(1<<(dir===0?0:i)),b=Z|(1<<(dir===0?i:0));if(a&b)continue;
    const C=core.map(r=>r.slice());
    for(let h=0;h<k;h++){if(a>>h&1)C[s][h]+=infty;if(b>>h&1)C[h][t]+=infty;}
    answer=Math.min(answer,constant+pay+flow(C,s,t));
   }return;
  }
  const [a,b]=unusual[j];
  branch(j+1,Y|a,Z|b,pay+1);
  for(let h=0;h<k;h++){if(a>>h&1)branch(j+1,Y,Z|1<<h,pay);if(b>>h&1)branch(j+1,Y|1<<h,Z,pay);}
 }
 branch(0,0,0,0);return answer;
}
let seed=6153;
function draw(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;}
let checks=0;
for(let k=3;k<=6;k++)for(let j=0;j<160;j++){
 const sites=[];
 for(let i=0;i<8;i++){const a=draw(k+1),b=draw(k+1);sites.push([a===k?0:1<<a,b===k?0:1<<b]);}
 for(let i=0;i<3;i++){const a=draw(1<<k),b=draw(1<<k);sites.push([a,b&~a]);}
 if(brute(k,sites)!==byCuts(k,sites))throw Error('cut mismatch');checks++;
}
for(let k=3;k<=9;k++){
 const ctr=Array.from({length:k},(_,i)=>[1<<i,1<<((i+1)%k)]);
 const split=ctr.flatMap(([a,b],i)=>{const z=1<<((i+2)%k);return [[a|z,b],[a,b|z]];});
 for(let S=0;S<1<<k;S++){
  if(ctr.filter(([a,b])=>visible(a,b,S)).length!==split.filter(([a,b])=>visible(a,b,S)).length)throw Error('split');
  checks++;
 }
}
console.log(checks);

```
