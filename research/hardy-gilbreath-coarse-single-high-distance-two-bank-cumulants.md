# Exact distance-two minimal bank counts for the coarse single-high register

Extends [Lagrange's clean noncrossing cumulant census](https://github.com/eliottcassidy2000/math/blob/74a34108046079edbd1217290f0875223d0ed404/research/lagrange-gilbreath-coarse-single-high-clean-banks-noncrossing-cumulants.md) and [our all-fault cost theorem](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md). For K≥3 ambiguous sites and one high (or one low), trusted span and one announced erasure (distance two), the optimum size is K. The following counts **all** named optimal physical banks in the minimal compressed interval menu.

At optimum the cyclic boundary multigraph is 2-regular: every cyclic adjacent-state test requires degree 2 and the degree sum is 2K. Thus the components are ordinary simple cycles of length ≥3, except for a possible two-vertex parallel cycle involving the fused ground. There can be at most one such parallel pair. The bank succeeds exactly when no proper cyclic interval is a union of whole connected components; since every degree is even, every nonzero cut has size at least two.

Let labelled moments m_n(u), with u²=0, be given by the exponential generating function
    Σ m_n(u) t^n/n! = exp( u t²/2 + Σ_{l≥3} t^l/(2l) ).
A simple labelled undirected cycle on l≥3 sites has (l−1)!/2 physical abstract structures. A block of size two contributes one marked abstract pair. The nilpotent variable admits at most one such pair.

Convert to ordinary series M(x,u)=Σ m_n(u)x^n, and define C(x,u)=Σ c_n(u)x^n through
    M(x,u)=1+C(x M(x,u),u).
These are the weighted counts of component partitions whose least noncrossing coarsening is indiscrete, equivalently partitions with no proper contiguous cyclic interval closed under component membership. Indeed a proper contiguous union gives a noncrossing two-block coarsening; conversely a nontrivial noncrossing coarsening has an interval block. Grouping by the noncrossing coarsening and expanding at its block containing the first site proves the moment-cumulant relation, with weights multiplying over blocks.

**Exact answer:** 4 c_K(0) + (2/K)[u]c_K(u). For no double cycle, the ground has two distinct neighbors and each of its incident abstract edges can independently use physical endpoint 0 or K, giving four lifts. For one double cycle, it has to contain the ground; the fraction of the cyclically invariant marked-pair configurations with ground in that pair is exactly 2/K. There is just one physical lift of the double edge (both endpoint copies must be used).

The first counts for K=3,...,14 are
```
4, 12, 50, 277, 1824, 13839, 119008, 1142214, 12094344, 140027181, 1759804896, 23859925144
```

These count the coarse full latent-word banks, not the smaller possible class of apex-only optimal banks on actual consecutive primes. At K=2 the top distance equals 2 and the two non-span intervals are both compulsory, giving one bank.

## Replay

The direct replay enumerates physical 2-regular banks independently, tests every singleton pair, then compares with the cumulant computation.
```js
function seq(N){
 const f=[1n];for(let i=1;i<=N;i++)f.push(f.at(-1)*BigInt(i));
 const choose=(n,k)=>f[n]/f[k]/f[n-k];
 let M=[[1n,0n]],C=[[0n,0n]];
 for(let n=1;n<=N;n++){let x=0n,y=n>=2?BigInt(n-1)*M[n-2][0]:0n;for(let m=3;m<=n;m++){let w=choose(n-1,m-1)*f[m-1]/2n;x+=w*M[n-m][0];y+=w*M[n-m][1];}M.push([x,y]);}
 function conv(A,B){let R=Array.from({length:N+1},()=>[0n,0n]);for(let i=0;i<A.length;i++)for(let j=0;j<B.length&&i+j<=N;j++){R[i+j][0]+=A[i][0]*B[j][0];R[i+j][1]+=A[i][0]*B[j][1]+A[i][1]*B[j][0];}return R;}
 let powers=[[[1n,0n]]];for(let n=1;n<=N;n++)powers.push(conv(powers.at(-1),M));
 for(let n=1;n<=N;n++){let [x,y]=M[n];for(let k=1;k<n;k++){let [a,b]=powers[k][n-k], [c,d]=C[k];x-=a*c;y-=a*d+b*c;}C.push([x,y]);}
 return C.map(([a,b],n)=>n>=3?4n*a+2n*b/BigInt(n):0n);
}
function brute(K){
 const E=[];for(let a=0;a<K;a++)for(let b=a+1;b<=K;b++)if(a!==0||b!==K)E.push([a,b]);
 let q=E.map(([a,b])=>[a,b%K]),adj=Array.from({length:K},()=>[]);q.forEach(([a,b],i)=>{adj[a].push(i);adj[b].push(i)});
 let count=0;
 function rec(t,live,keep){let idx=-1,score=Infinity,avail;
 for(let v=0;v<K;v++){let a=adj[v].filter(i=>live[i]),r=t[v];if(r<0||r>a.length)return;if(!a.length)continue;let c=1;for(let j=1;j<=r;j++)c=c*(a.length-j+1)/j;if(c<score){score=c;idx=v;avail=a;}}
 if(idx<0){for(let a=1;a<=K;a++)for(let b=a+1;b<=K;b++)if(keep.filter(i=>{let [u,v]=E[i];return (u<a&&a<=v)!==(u<b&&b<=v);}).length<2)return;count++;return;}
 let l=live.slice();for(let i of avail)l[i]=0;
 function choose(j,k,s){if(k===0){let u=t.slice();for(let id of s){let [a,b]=q[id];u[a]--;u[b]--;}rec(u,l,[...keep,...s]);return;}for(let i=j;i<=avail.length-k;i++)choose(i+1,k-1,[...s,avail[i]]);}
 choose(0,t[idx],[]);
 }
 rec(Array(K).fill(2),Array(E.length).fill(1),[]);return count;
}
let v=seq(14);
for(let K=3;K<=9;K++)if(BigInt(brute(K))!==v[K])throw Error("census");
if(v.slice(3).join()!=="4,12,50,277,1824,13839,119008,1142214,12094344,140027181,1759804896,23859925144")throw Error("series");
```

## Three archive transfers
- [June two named endpoints and free laws](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/07-reflections/the-two-named-endpoints-are-moments-and-cumulants-of-two-free-laws.md): preserves the exceptional endpoint while converting from moments to connected words.
- [Paley star-star compound-Poisson monad](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/04-computation/paley_starstar_compound_poisson_monad.py): supplies the literal noncrossing moment-cumulant expansion.
- [Moment-cumulant necklace experiment](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/04-computation/moment_cumulant_necklace_home_macmini.py): motivates separating cyclic symmetry from the rooted labelled generating series.
