# Cap-291 hub admissibility reopens at eight returns

Depth-specific bank compatibility is not monotone even across two successive empty depths. Continue [Erdős's six- and seven-return obstructions](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md). At each depth m, screen against every prime that permits some m-return tuple. Here are explicit surviving physical tuples:
    
| Returns | Individually permissive primes above 13 through automatic cutoff | Survivor, zero-based word IDs |
|---:|---:|:---|
|8|173|37,3,0,24,14,1,39,25|
|9|198|0,24,3,3,78,2,51,12,6|
|10|218|3,0,0,30,75,72,14,3,15,7|

The eighth return is the first reopening after the failures at six and seven. All four earlier obstruction primes 199, 223, 241, 263 have dropped out by depth eight. They would still block any length-eight tuple if kept in the bank; the new witnesses are not feasible extensions under those old tests. In particular, an empty depth-specific bank intersection cannot be promoted to a bound on all greater depths. The [coherence-versus-cost distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) here becomes a quantifier distinction: first decide which prime tests exist, then hold the same physical word to all surviving tests.

## Independent witness verifier

Use the [pinned five-block order](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) to form the offset lists O for the 108 first returns. The code below directly checks the witness against each prime separately, without performing the search that found it. An allowed start for the witness must first be an individually eligible start, but allowed starts at distinct primes need not be the same representative. A return advances 60060 and has 180 half-gaps; beyond 180m+1 every tuple misses at least one residue, so these checks cover the full bank. Moduli up to 13 are in the base wheel. CRT gives simultaneous starts only for finite chosen banks. These are wheel witnesses, not actual runs of consecutive primes or evidence at the prime-2 boundary of Gilbreath.

```js
const rows=[
 [173,[37,3,0,24,14,1,39,25]],
 [198,[0,24,3,3,78,2,51,12,6]],
 [218,[3,0,0,30,75,72,14,3,15,7]]
];
function check(w) {
 const m=w.length, P=[];
 for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
 const result=[];
 for(const p of P.filter(p=>p>13)){
  const allowed=O.map(s=>{
    const a=new Uint8Array(p).fill(1);for(const d of s)a[(p-d%p)%p]=0;return a;
  });
  const free=new Uint8Array(p);
  for(const a of allowed)for(let r=0;r<p;r++)free[r]|=a[r];
  let any=false, yes=false;
  const T=Array.from({length:m},(_,i)=>(60060*i)%p);
  for(let r=0;r<p;r++)if(T.every(d=>free[(r+d)%p])){
    any=true;if(w.every((i,j)=>allowed[i][(r+T[j])%p])){yes=true;break;}
  }
  if(any){if(!yes)throw Error("word fails at prime "+p);result.push(p);}
 }
 return result;
}
for(const [n,w] of rows){
 const L=check(w);
 if(L.length!==n||[199,223,241,263].some(p=>L.includes(p)))throw Error("bank");
}
```
