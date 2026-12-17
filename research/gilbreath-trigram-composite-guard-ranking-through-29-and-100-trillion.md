# Rank the sharp trigram templates by forced interior composites

Take the [two span-116 words and the two span-176 words](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md). For each viable start class modulo the wheel, record which *unwanted even offsets* are already forced divisible by a wheel prime. Odd offsets from an odd start are already even and are not included in the score. This extends the [complement Pareto audit through prime 19](https://github.com/eliottcassidy2000/math/blob/2343823455acc2d8007e709561212ef9d2393b3d/research/gilbreath-trigram-wheel-complement-pareto.md) to prime 29 and checks the winning classes against actual primes. It ranks candidates, not their true prime probabilities.

The wheel is 6,469,693,230. Here “guards” counts distinct unwanted sites forced composite in each template; scores across two templates count their occurrences in the two windows separately. All named tested starts greatly exceed every guarding prime.

| Test | Viable wheel classes | Maximum guard score | Number attaining it | Least maximizing residue |
|---|---:|---:|---:|---:|
| Span 116, A alone | 437,760 | 42 of 48 | 4 | 1,867,755,077 |
| Span 116, B alone | 273,600 | 42 of 48 | 27 | 673,230,527 |
| Span 176, shared phase | 134,064 | 64 of 78 in each | 8 | 115,073,507 |
| Span 116, A then B, separation 180 | 3,360 | (40,39) of (48,48) | 6 | 3,538,384,247 |
| Span 116, B then A, separation 450 | 1,638 | total 76 of 96 | 15 | 25,677,467 |

The last row's top score splits as (38,38) in nine phases, (39,37) in five, and (37,39) in one. With the unshifted shared phase for span 176, each phase necessarily scores the same on both sides: the guarded set is simply the composite wheel mask across the
whole span, disjoint from both lists of required sites. The two cross-required offsets on each side (A's unwanted 80 and 84; B's unwanted 26 and 96) can never be guarded by a prime on a shared wheel, no matter how far the wheel is extended. This obstruction is to the **shared guard**, not to actual realization of the two words at different starts.

## The three extras at the span-116 near-hit

The [actual near-hit](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md) at 4,765,372,877 had unwanted primes at 20,56,72. A **two-prime** bank is optimal to guard these three positions through prime 29. Only 13 can hit an allowable pair: 20 and 72 agree modulo 13. The precise minimum banks have start 6 mod 13 and one of 10 mod 11, 12 mod 17, 1 mod 19, or 13 mod 23 to kill 56. To check minimality beyond just searching the wheel: any single guard of two sites divides their difference, and the only possible divisors are 2,3,13. At 2 and 3 no legal class hits any of the three sites; 13 can only hit the indicated pair. Each chosen congruence avoids all required sites, so the banks extend by CRT.

Exactly 39,999 A classes through prime 29 kill all three extras. Among the four globally maximal A classes, **only one** does: 1,867,755,077. The other three kill respectively one, two and two targets. The near-hit itself has only 39 guards; 6,300 A classes score strictly higher at this wheel depth. Thus targeting the three observed extras and maximizing the whole guard count are distinct rankings.

## Exact sweep of the highest-ranked classes

I tested the maximizers in every row up to final prescribed prime 100,000,000,000,000. At each candidate progression use primes 31–199 on required sites and then base-2 Fermat rejection. No survivor passes even the full required tuple test:

| Test | Starts checked | Pass primes 31–199 | Pass all required-site base-2 tests |
|---|---:|---:|---:|
| A116 alone | 61,826 | 462 | 0 |
| B116 alone | 417,329 | 3,148 | 0 |
| A176 on a top shared class | 123,656 | 1,081 | 0 |
| B176 on a top shared class | 123,656 | 1,068 | 0 |
| A116→B116 at 180, both tuples | 92,739 | 4 | 0 |
| B116→A116 at 450, both tuples | 231,851 | 13 | 0 |

Every tested integer is above the sieving primes. A Fermat rejection proves compositeness; the argument never promotes a passing pseudoprime. Zero survivors is a statement only about the listed top phases. Lower-scoring starts and other words are untouched, so neither this experiment nor the wheel ranking establishes a consecutive-prime impossibility.

Archive techniques: [pinned CRT guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) distinguish wanted sites from holes; [common-wheel switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) keep a shared phase separate from independent phases; [adaptive guard coverage](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-guard-irrelevant-bit-and-adaptive-coverage.md) suggests ranking by the surviving mask rather than by the number of nominal checks. In the CRT computation masks are unions, so a site hit by two primes counts only once.

```js
const off=(b,swap)=>{const W=swap?[1,2,4,b,2,4,6,b,2,1]:[1,2,4,6,b,2,4,b,2,1];let a=[0];for(const g of W)a.push(a.at(-1)+2*g);return a};
const T=[off(18,0),off(18,1),off(33,0),off(33,1)];
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
function pop(x){let n=0;while(x){n++;x&=x-1n;}return n;}
function calc(I,z,opt={}){
 const O=I.map((i,j)=>T[i].map(t=>t+(opt.shifts?.[j]??0))),required=new Set(O.flat()),U=O.map(a=>Array.from({length:(a.at(-1)-a[0])/2-1},(_,i)=>a[0]+2*(i+1)).filter(x=>!a.includes(x)));
 const P=primes.filter(p=>p<=z),width=O[0].at(-1),full=U.map(a=>(1n<<BigInt(a.length))-1n);
 let M=1;const maps=P.map(p=>{
  let mv=M%p,inv=1;while(inv*mv%p!==1)inv++;const mod0=M;M*=p;
  return {p,M:mod0,inv,choices:Array.from({length:p},(_,a)=>a).filter(a=>[...required].every(x=>(a+x)%p)).map(a=>[a,U.map(B=>B.reduce((s,x,i)=>s|((a+x)%p?0n:1n<<BigInt(i)),0n))])};
 });
 let count=0,score=-1,countMax=0,first=null,hist={},pair=new Map(),distinct=new Set();
 function go(k,r,v){
  if(k===maps.length){
    const w=v.map(pop),sum=w.reduce((a,b)=>a+b,0),key=w.join(",");
    count++;hist[sum]=(hist[sum]??0)+1;pair.set(key,(pair.get(key)??0)+1);distinct.add(v.join(","));
    if(opt.targets){const n=opt.targets.filter(t=>!U[0].includes(t)||((v[0]>>BigInt(U[0].indexOf(t)))&1n)).length;hist['target'+n]=(hist['target'+n]??0)+1;}
 if(sum>score){score=sum;countMax=0;first=null;opt.top=[];}
    if(sum===score){(opt.top??=[]).push([r,v.map((x,j)=>U[j].filter((t,i)=>!(x>>BigInt(i)&1n)))]);countMax++;if(first===null||r<first[0])first=[r,w,v.map((x,j)=>U[j].filter((t,i)=>!(x>>BigInt(i)&1n)))];}
    return;
  }
  const {p,M,inv,choices}=maps[k]; for(const [a,w] of choices){const q=((a-r%p+p)*inv)%p;go(k+1,r+M*q,v.map((x,i)=>x|w[i]));}
 }
 if(!opt.sizeOnly)go(0,0,U.map(()=>0n));
 return {top:opt.top??[],O,I,z,M,size:maps.map(x=>x.choices.length),total:maps.reduce((z,x)=>z*x.choices.length,1),U:U.map(x=>x.length),count,score,countMax,first,distinct:distinct.size,hist,pair:[...pair].sort((a,b)=>b[1]-a[1]),perma:U.map(A=>A.filter(x=>required.has(x)))};
}
function search(C,limit){const primes=Array.from({length:199},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return p>=2;}).filter(p=>p>29),M=C.M,results=[];function fermat(x){const m=BigInt(x);let s=1n,d=m-1n,b=2n;for(;d;d>>=1n,b=b*b%m)if(d&1n)s=s*b%m;return s===1n;}
function exact(x){if(x%2===0)return x===2;for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return x>1;}
for(let w=0;w<C.O.length;w++){if(C.I.length===2&&C.I[0]<2&&w>0)break;
 const O=C.I.length===2&&C.I[0]<2?[...new Set(C.O.flat())]:C.O[w];
 const poor=C.I.length===2&&C.I[0]<2?-1:w;let total=0,sieved=0,prob=0;const out=[];
 const masks=primes.map(p=>{let a=new Uint8Array(p);for(let o of O)a[(p-o%p)%p]=1;return a;});
 for(const [r,sets] of C.top){for(let x=r;x+O.at(-1)<=limit;x+=M){
  total++;
  if(primes.some((p,i)=>masks[i][x%p]))continue;
  sieved++;if(!O.every(d=>fermat(x+d)))continue;
  prob++;if(!O.every(d=>exact(x+d)))continue;
  const left=poor<0?[...new Set(sets.flat())]:sets[w];out.push([x,left.filter(d=>exact(x+d))]);
 }}results.push({w,total,sieved,prob,out});
}return results;}
const C=[[0],[1],[2,3],[0,1],[1,0]].map((i,k)=>calc(i,29,
 k===3?{shifts:[0,180]}:k===4?{shifts:[0,450]}:k===0?{targets:[20,56,72]}:{}));
if(String(C.map(x=>x.score))!=="42,42,128,79,76"||
   String(C.map(x=>x.countMax))!=="4,27,8,6,15"||
   C[0].hist.target3!==39999||
   C[0].top.filter(([,m])=>[20,56,72].every(x=>!m[0].includes(x))).map(x=>x[0]).join()!=="1867755077")throw Error("rank");
const R=C.flatMap(x=>search(x,1e14));
if(String(R.map(x=>x.total))!=="61826,417329,123656,123656,92739,231851"||
   String(R.map(x=>x.sieved))!=="462,3148,1081,1068,4,13"||R.some(x=>x.prob))throw Error("sweep");
```

## The next guard budget breaks an equal-score tie

The [wheel through 31 result](https://github.com/eliottcassidy2000/math/blob/1d8c30a2325c26a810920311c2962044056b1a35/research/gilbreath-trigram-wheel-31-sharp-composite-coverage-and-separation.md) reaches 83 of 96 at separation 180. The two exact maximizing starts mod 200,560,490,130 are 50,497,832,237 and 198,279,246,017. They are **not** equivalent as guard starts: optimally finishing the residual mask takes **10** more primes at the first but **9** at the second.

For each unused prime q up to the total span 296, form every allowed mask that covers at least two remaining holes; these are determined by a single residue and must miss all required positions. Dynamic programming stores, for each union mask, the minimum number of primes used, advancing each prime once. Minimize this count plus the number of uncovered sites. The uncovered sites can each be guarded by a different fresh prime above 296; conversely any guard that covers only one site can be replaced by one of those fresh primes, without losing coverage elsewhere. This proves the exact additional cost for these two tied wheel residues (not a global optimum over lower-scoring residues).

For the nine-prime plan, use start residues 21 mod 41, 34 mod 53, 21 mod 101 and 51 mod 107. The five remaining singleton offsets measured from the first start are 30, 42, 212, 216 and 276. At the other phase, one optimal plan uses 41, 43 and 101 for the multiple hits and leaves seven singleton offsets. Thus selecting the smallest maximizing residue would spend one more guard prime.

Run this block after the one above for the exact continuation certificate.
```js
function finish(O,holes,Q){let tab=new Map([[0,[]]]);
const N=Math.max(...O)-Math.min(...O);
for(let p=Q+1;p<=N;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(q=>p%q===0))continue;
 const L=Array.from({length:p},(_,a)=>a).filter(a=>O.every(z=>(a+z)%p)).map(a=>[a,holes.reduce((m,z,i)=>m|(((a+z)%p===0)<<i),0)]).filter(z=>z[1]&&(z[1]&(z[1]-1)));
 let cur=new Map(tab);for(const [s,v] of tab)for(const [a,m] of L)if(!cur.has(s|m)||cur.get(s|m).length>v.length+1)cur.set(s|m,v.concat([[p,a]]));tab=cur;
}
let best;
for(const [s,l] of tab){const rest=holes.filter((x,i)=>!(s>>i&1));if(!best||l.length+rest.length<best[0])best=[l.length+rest.length,l,rest];}
return best;}
const K=calc([0,1],31,{shifts:[0,180]});
if(K.score!==83||K.countMax!==2)throw Error("wheel tie");
const G=K.top.map(([r,h])=>[r,finish(K.O.flat(),h.flat(),31)[0]]).sort((a,b)=>a[0]-b[0]);
if(JSON.stringify(G)!=="[[50497832237,10],[198279246017,9]]")throw Error("continuation");
```
