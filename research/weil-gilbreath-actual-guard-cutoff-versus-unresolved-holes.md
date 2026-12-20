# Exact fixed-start cutoff and unresolved-hole tradeoff after one report erasure

At an actual consecutive-prime run, use all odd-prime divisibility reports up to cutoff p. An erasure removes one report (one prime, not one hole). After an adversarial such erasure, the sharp number of skipped addresses not certified composite is
```
U(p) + max_l |{h : the unique prime factor ≤p of N+h is l}|,
```
where U is the number with no report even before erasure. Every hole with two reports remains covered. Deleting a prime removes exactly the singleton-report holes that use it. This also proves no *subset* of the allowed reports can improve the guarantee.

Complementing the [zero-unresolved exact cutoff](https://github.com/eliottcassidy2000/math/blob/bda2f2ceb5d0d49c7c57a93a480d097d252fa7fe/research/weil-gilbreath-actual-record-guard-one-erasure-optima.md), here is the least cutoff guaranteeing at most b unresolved addresses after the erasure, for the same six actual starts:

| Start | b=0 | b=1 | b=2 | b=3 | b=4 |
|---:|---:|---:|---:|---:|---:|
| 456,792,191 | 152,264,093 | 152,264,089 | 152,264,083 | 10,663 | 389 |
| 4,771,759,919 | 1,590,586,663 | 39,409 | 2,687 | 587 | 193 |
| 591,027,781,433 | 84,432,540,217 | 84,432,540,211 | 334,177 | 34,319 | 11,027 |
| 1,311,466,727 | 145,718,527 | 4,093 | 3,407 | 2,693 | 269 |
| 5,658,477,233 | 1,131,695,447 | 17,839 | 1,987 | 787 | 419 |
| 4,034,348,767 | 1,344,782,927 | 448,260,979 | 53,629 | 25,759 | 6,011 |

At the cap-seven nine-run starting at 591027781433, the original no-erasure cutoff 334177 already tolerates one lost report with **at most two** unresolved holes: both +44 and +86 are then reported only by 7. Allowing at most one instead raises the cutoff to 84432540211, which supplies a backup for +44; covering +86 twice takes 84432540217.

This is a **fixed-integer** analogue of the [budgeted random CRT-phase criterion](https://github.com/eliottcassidy2000/math/blob/68f64324c2d00334a1a8e2fbefcc7b9079a6ee9c/research/cauchy-gilbreath-cap-seven-budgeted-density-peaks.md); the prime phases in the current calculation cannot be changed. Exact trial division of only the stated skipped integers yields the whole staircase. The named singleton buckets are the link to the [erasure graph's edge union](https://github.com/eliottcassidy2000/math/blob/88c49df3f160c252d78ca4d0bf113b026e9efacb/research/hadamard-gilbreath-spare-primes-edge-union-theorem.md): the cost of removing a guard lives on its named incidence, not just a total coverage count. Keeping the singleton mark, as in the [Hoffman two-shore screen](https://github.com/eliottcassidy2000/math/blob/6f185045408174bb8ceb852aa5e2e1daa2de453e/research/weil-gilbreath-six-record-tapes-sharp-adjacency-guards.md), is necessary to tell which prime produces the worst loss. Neither the empirical staircases nor their shape analogies bound unrestricted prime runs.

```js
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const factors=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 const A=H.map(h=>factors(n+h)),P=[...new Set(A.flat())].sort((a,b)=>a-b);
 let last=H.length+1,R=[];
 for(let p of [1,...P]){let bins={},zero=[];for(let i=0;i<A.length;i++){const F=A[i].filter(x=>x<=p);if(!F.length)zero.push(H[i]);else if(F.length===1)(bins[F[0]]??=[]).push(H[i]);}
   const m=Math.max(0,...Object.values(bins).map(x=>x.length)),w=zero.length+m;
   if(w<last){R.push({p,w,z:zero.length,m,b:Object.entries(bins).filter(x=>x[1].length===m)});last=w;}
 }
 return {n,w,all:R};}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]],B=[[456792191,152264093,152264089,152264083,10663,389],[4771759919,1590586663,39409,2687,587,193],[591027781433,84432540217,84432540211,334177,34319,11027],[1311466727,145718527,4093,3407,2693,269],[5658477233,1131695447,17839,1987,787,419],[4034348767,1344782927,448260979,53629,25759,6011]];
for(let i=0;i<A.length;i++){const r=frontier(...A[i]);const t=[r.n,...[0,1,2,3,4].map(k=>r.all.find(y=>y.w<=k).p)];if(JSON.stringify(t)!==JSON.stringify(B[i]))throw Error(JSON.stringify(t));console.log(t);}
```
