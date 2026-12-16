# Pairwise sharp prime seams stop after four packets

[Lagrange's two-packet minima](https://github.com/eliottcassidy2000/math/commit/c7183fb982050a4bc42f08ad53bb03a0403a266a) give half-strides D=(60,63;72,75) for ordered six-gap types 3 and 6. These are starts-to-starts in half-offset units. Any later endpoint-admissible seam increases that half-stride by 15k with k>=0 (the same mod-3 and mod-5 conditions remain necessary). We call a seam tight if k=0. The aim is to move beyond [one repeated packet and one stride](https://github.com/eliottcassidy2000/math/commit/589e03b8dcc66c8cffb5a47b55bc6c8efa02195f): both the packet type and seam may now vary.

**Exact finite result.** Only one locally admissible four-packet word uses three tight seams: 6366, at half-offset starts 0,72,135,210. No five-packet word is all tight, with primes 7 and 11 already sufficient to prove it. The minimum total surcharge at five packets is two units (60 in actual gap length), attained uniquely by 36366 with surcharge vector (2,0,0,0). For 3 through 8 packets the least total surcharge is 0,0,2,4,6,8 units, attained by 4,1,1,4,2,3 marked order-and-surcharge schedules respectively. No prime bigger than the total number of endpoints needs checking, and opposite parity is cleared by 2.

**Exact long-train local model.** If only the listed wheel primes are required, the optimal asymptotic average surcharge is a cycle mean. The finite-state sweep gives:

| Legality primes in addition to 2,3,5 | States | Least mean surcharge units | Least mean seam half-gap |
| --- | ---: | ---: | ---: |
| 7 | 6 | 0 | 5 |
| 7,11 | 33 | 14/13 | 268/13 |
| 7,11,13 | 249 | 333/139 | 5632/139 |

The last column minimizes the actual *gap* (half units), not the surcharge or the starts-to-starts stride; its objective adds D_ab−end(A) to 15k. These are exact for the indicated finite wheels, not claimed simultaneous optima for all primes or actual prime trains. The cost of adding one or two named primes is not read from the pairwise minima.

## Proof and certificate

For a finite word, OR the occupied residue masks as each packet is appended. A complete mask at any prime is fatal. This gives the census and admits the usual CRT forcing of non-endpoint compositeness with sufficiently large private primes, conditional on a prime-tuples conjecture for actual joint prime occurrence. It does not change the admissibility conditions.

For an arbitrarily long train in a fixed wheel, translate the unused residue at every prime to 0 by CRT. The state is (type, start mod M), M the product of the wheel primes other than 2,3,5. Keep precisely states whose seven endpoint offsets avoid zero. For states (a,s),(b,t) the cheapest legal displacement has k=(t−s−D_ab)/15 modulo M chosen in 0,...,M−1. That division is modulo M, so it is defined. A more expensive congruent edge confers no additional legality. All finite-wheel starts and transitions are recovered this way, with 2,3,5 synchronized by the pairwise congruences. Repeating a cycle returns to identical local data; its positive stride can be lifted without overlaps. Conversely any walk decomposes as cycles and a bounded residual simple path. Hence the asymptotic mean equals the least cycle mean.

The checker below computes candidate ratios with a path recurrence, and *proves* each ratio c/d independently by two integer certificates: potential h(j) <= h(i)+d w(i,j)−c on every transition, and a cycle of tight inequalities. Sum along every cycle for the lower bound; the tight cycle realizes equality.

```js
function wheel(P,actual=false){
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],M=P.reduce((a,b)=>a*b,1);
const S=[];for(let a=0;a<2;a++)for(let t=0;t<M;t++)if(P.every(p=>E[a].every(e=>(e+t)%p)))S.push([a,t]);
const n=S.length,inv=Array.from({length:M},(_,i)=>i).find(i=>15*i%M===1), w=S.map(([a,s])=>S.map(([b,t])=>(actual?D[a][b]-E[a].at(-1):0)+(actual?15:1)*(((t-s-D[a][b])*inv%M+M)%M)));
const F=[new Float64Array(n)];for(let k=1;k<=n;k++){let g=new Float64Array(n);g.fill(Infinity);for(let i=0;i<n;i++)for(let j=0;j<n;j++)g[j]=Math.min(g[j],F[k-1][i]+w[i][j]);F.push(g);}
let best=[Infinity,1];for(let i=0;i<n;i++){let r=[-Infinity,1];for(let k=0;k<n;k++){let s=[F[n][i]-F[k][i],n-k];if(s[0]*r[1]>r[0]*s[1])r=s;}if(r[0]*best[1]<best[0]*r[1])best=r;}
const gcd=(a,b)=>b?gcd(b,a%b):a;let g=gcd(...best);best=best.map(x=>x/g);
let h=new Float64Array(n);for(let k=0;k<n-1;k++){for(let i=0;i<n;i++)for(let j=0;j<n;j++)h[j]=Math.min(h[j],h[i]+w[i][j]*best[1]-best[0]);}
let Z=S.map((_,i)=>S.map((_,j)=>j).filter(j=>h[j]===h[i]+w[i][j]*best[1]-best[0]));
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(h[j]>h[i]+w[i][j]*best[1]-best[0])throw Error('certificate');
const active=new Map(),seen=new Set(),stack=[];let cycle;
function dfs(i){if(active.has(i)){cycle=stack.slice(active.get(i));return true;}if(seen.has(i))return false;active.set(i,stack.length);stack.push(i);for(const j of Z[i])if(dfs(j))return true;active.delete(i);stack.pop();seen.add(i);return false;}
for(let i=0;i<n;i++)if(dfs(i))break;
return {P,M,n,best,cycle:cycle?.map((i,k)=>[S[i],w[i][cycle[(k+1)%cycle.length]]]),h:[...h]};}
for(const [P,n,s,g] of [
 [[7],6,"0,1","5,1"],[[7,11],33,"14,13","268,13"],[[7,11,13],249,"333,139","5632,139"]
])for(const [actual,target] of [[false,s],[true,g]]){
 const x=wheel(P,actual),[c,d]=x.best;
 if(x.n!==n||x.best.join()!==target||!x.cycle.length||
    x.cycle.reduce((t,v)=>t+d*v[1]-c,0)!==0)throw Error([P,actual,x.best]);
}
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]], D=[[60,63],[72,75]];
for(const [n,M,C] of [[3,0,4],[4,0,1],[5,2,1],[6,4,4],[7,6,2],[8,8,3]]){
 const P=Array.from({length:7*n-2},(_,i)=>i+3).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
 const full=P.map(p=>(1n<<BigInt(p))-1n), W=P.map(p=>E.map(e=>Array.from({length:p},(_,t)=>e.reduce((r,k)=>r|1n<<BigInt((k+t)%p),0n))));
 function run(B){const z=[];function rec(a,s,w,ks,R,b){
  if(w.length===n){z.push(w+":"+ks);return;}
  for(let c=0;c<2;c++)for(let k=0;k<=b;k++){
   const t=s+D[a][c]+15*k,N=R.map((m,i)=>m|W[i][c][t%P[i]]);
   if(N.every((m,i)=>m!==full[i]))rec(c,t,w+(c?6:3),[...ks,k],N,b-k);
  }}
  if(B>=0)for(let a=0;a<2;a++)rec(a,0,a?"6":"3",[],W.map(x=>x[a][0]),B);return z;
 }
 const z=run(M);
 if(run(M-1).length||z.length!==C||n===4&&z[0]!=="6366:0,0,0"||n===5&&z[0]!=="36366:2,0,0,0")throw Error([n,z]);
}
```

Source-first: [named tetrahedral seams](https://github.com/eliottcassidy2000/abstract-structures/commit/9c27babcc36da5a53934bbea0b0fa75687675516) distinguish a named state from an aggregate parity, and [sparse support versus fractional trace](https://github.com/eliottcassidy2000/abstract-structures/commit/a41f775aea05822608cd56879d01691bb28fc0b8) separates an exact finite stock from a trace relaxation. Three lateral draws: [Ferrers repairs in Hoffman–Singleton](https://github.com/eliottcassidy2000/math/commit/c236717fb9cbd59d3382ff1e3ed7e98c07987233), [golden-chain tiling memory](https://github.com/eliottcassidy2000/math/commit/b1341287ef71832e60d9ea5d8efbba74c95ac846), [common Möbius drift of Witt jets](https://github.com/eliottcassidy2000/math/commit/27d9a948f3a7d743de45722cd290d4e510444284). These are design comparisons rather than implications. Nothing here establishes a prime train passing every prime wheel simultaneously at a uniform finite average cost, or proves Gilbreath.

[All-wheel continuation: busiest-lane packing proves no bounded mean stride](https://github.com/eliottcassidy2000/math/blob/6a82c3407981b22eabf4538436eb7bdc6c92bd6c/research/gilbreath-mixed-packet-busiest-lane-lower-bound.md).
