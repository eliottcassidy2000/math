# Span 236: all ten entrance-specific blocker ceilings and prime counts

The [span-236 blocker result](https://github.com/eliottcassidy2000/each-problem/blob/3ff45178f110dd15bb8a93e813bccfac1ccefce6/gilbreath/mod-five-span-236-exact-blocker-wheel-and-ten-trillion-scan.md) reaches four entrance classes at the optimal unrestricted ceiling 71. Keeping the entrance marked gives the **complete** ceiling spectrum: four first extend at 71, two more at 73, and the final four at 79. At each entrance's optimal ceiling, the table also gives the minimum number of *additional* blocker primes above 13, not counting the five fixed odd wheels or parity.

| b mod 5 | c mod 13 | Actual entrance mod 30030 | Least ceiling | Fewest additional primes at that ceiling |
|--:|--:|--:|--:|--:|
| 1 | 3 | 16283 | 79 | 15 |
| 1 | 6 | 4733 | 71 | 14 |
| 1 | 7 | 20903 | 71 | 14 |
| 1 | 8 | 7043 | 73 | 15 |
| 1 | 11 | 25523 | 79 | 16 |
| 2 | 3 | 4271 | 79 | 16 |
| 2 | 6 | 22751 | 73 | 15 |
| 2 | 7 | 8891 | 71 | 14 |
| 2 | 8 | 25061 | 71 | 14 |
| 2 | 11 | 13511 | 79 | 15 |

Thus an entrance modulo the small wheel can survive marked primality but fail the composite covering requirement at the global-best ceiling. At 71 all 14 primes above 13 are necessary; at 79 a class can need 15 or 16, including the new largest prime. Reflection x→118−x in half-offset units sends (b,c) to (3−b mod 5,1−c mod 13), pairing equal rows. These are CRT guards, not an occurrence of the fourteen marked primes.

## Exact branching and matching

Use half-offsets O and let R be the skipped offsets left unguarded by (2,b,3,4,c) at (3,5,7,11,13). A prime offers one residue class avoiding O. The source search assigns the selected multi-cover classes in increasing prime order; a skipped prime can still be used for at most one remaining unguarded offset, using bipartite matching. This is exhaustive because in any cover one can visit the primes in order, charging each offset only to its first chosen covering class. A class meeting at most one then-uncovered point can be held for a singleton without blocking that original assignment. If matching covers all remaining offsets using within the budget, the found singleton choices finish the branch.

The extra budget bound is as follows. With k primes still affordable, for each unprocessed prime take its largest potential excess coverage above one. Even ignoring incidences between classes, the remaining primes can cover at most k plus the sum of the k largest of those excesses. Earlier singleton-only primes contribute at most one and have no excess. This necessary bound is combined with the earlier maximum-matching bound; it does not assert independence. Certify each exact pair by testing the preceding prime ceiling, the proposed ceiling with one fewer prime, and a literal valid cover at the displayed rank. A prime number above the ceiling cannot be used; conversely a literal cover gives one CRT class.

## Replay

```js
const O=[0,9,18,28,40,49,54,64,69,78,90,100,109,118],U=Array.from({length:119},(_,i)=>i).filter(i=>!O.includes(i));
function ptest(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const allowed=p=>Array.from({length:p},(_,a)=>a).filter(a=>!O.some(x=>x%p===a));
function solve(cap,only,limit=Infinity){
 const P=Array.from({length:cap+1},(_,p)=>p).filter(p=>p>13&&ptest(p));
 let prefixes=[[]];for(const p of [3,5,7,11,13])prefixes=prefixes.flatMap(q=>allowed(p).map(a=>[...q,[p,a]]));
 if(only)prefixes=prefixes.filter(x=>String(x)===String(only)); let visits=0;
 for(const pref of prefixes){
  const R=U.filter(x=>!pref.some(([p,a])=>x%p===a));
  const B=R.map((x,i)=>1n<<BigInt(i)),ALL=(1n<<BigInt(R.length))-1n,opts=P.map(p=>allowed(p).map(a=>[a,R.reduce((m,x,i)=>x%p===a?m|B[i]:m,0n)]).filter(([a,M])=>M));
  const pop=n=>{let c=0;while(n){n&=n-1n;c++;}return c;};
  const linked=R.map((x,i)=>P.flatMap((p,j)=>O.some(y=>y%p===x%p)?[]:[j]));
  function go(i,T,extras){
   visits++;
   if(!T)return extras; if(extras.length>=limit)return null;
   const match=Array(P.length).fill(-1);let cov=0;
   function aug(k,seen){for(const j of linked[k])if(!(used&(1n<<BigInt(j)))&&!seen[j]){
    seen[j]=true;if(match[j]<0||aug(match[j],seen)){match[j]=k;return true;}
   }return false;}
   let used=0n;for(const [j] of extras)used|=1n<<BigInt(j);
   for(let k=0;k<R.length;k++)if((T&B[k])&&aug(k,[]))cov++;
   const n=pop(T);
   if(cov===n&&n+extras.length<=limit)return extras.concat(match.flatMap((a,j)=>a<0?[]:[[j,R[a]%P[j]]]));
   let slack=0,j=-1,gains=[];
   for(let u=i;u<P.length;u++){let best=0;for(const [,M] of opts[u])best=Math.max(best,pop(M&T));if(best>=2){if(j<0)j=u;slack+=best-1;gains.push(best-1);}}
   if(cov+slack<n||j<0)return null;let k=limit-extras.length;if(k+gains.sort((a,b)=>b-a).slice(0,k).reduce((a,b)=>a+b,0)<n)return null;
   const Q=opts[j].map(([a,M])=>[a,M&T]).filter(([,M])=>pop(M)>1).sort((a,b)=>pop(b[1])-pop(a[1]));
   for(const [a,M] of Q){const t=go(j+1,T&~M,[...extras,[j,a]]);if(t)return t;}
   return go(j+1,T,extras);
  }
  const ans=go(0,ALL,[]);
  if(ans)return {cap,visits,pref,R,ans:pref.concat(ans.map(([j,a])=>[P[j],a]))};
 }
 return {cap,visits};
}

const D=[[1,3,79,15],[1,6,71,14],[1,7,71,14],[1,8,73,15],[1,11,79,16],[2,3,79,16],[2,6,73,15],[2,7,71,14],[2,8,71,14],[2,11,79,15]];
let pre=[[]];for(const p of [3,5,7,11,13])pre=pre.flatMap(q=>allowed(p).map(a=>[...q,[p,a]]));
if(pre.length!==D.length)throw Error("entrance count");
for(const [b,c,p,k] of D){
 const q=pre.find(q=>q[1][1]===b&&q[4][1]===c);
 let smaller=p-1;while(!ptest(smaller))smaller--;
 if(solve(smaller,q).ans||solve(p,q,k-1).ans)throw Error("minimality");
 const sol=solve(p,q,k).ans;
 if(!sol||sol.length!==5+k||new Set(sol.map(x=>x[0])).size!==sol.length||
    Math.max(...sol.map(x=>x[0]))!==p||
    !Array.from({length:119},(_,j)=>j).every(j=>O.includes(j)!==sol.some(([p,a])=>j%p===a)))
   throw Error("invalid cover");
 console.log(b,c,p,k,sol);
}
```

## Archive transfers

- [Covering-min confinement as a separate piece](https://github.com/eliottcassidy2000/math/commit/4d6334d89fc207f5719b21e2ccfd72b752a5b5ab): separate a finite covering requirement from the larger existential claim. Here the marked primeness problem remains even when every hole is guarded.
- [Multi-killer covering-min rigidity](https://github.com/eliottcassidy2000/math/commit/c8fd0ce89bf3f9d6cfd7db175e74918985c3800a): watch where multiple local witnesses compete for one allowed slot. Here one prime cannot assign two distinct residue classes.
- [Cayley staircase reflection](https://github.com/eliottcassidy2000/math/commit/619d7526ec4122c565210fccc8ea0752af47d22f): check the actual operation under reflection; here it carries a marked entrance to its conjugate class, not to the same named class.
