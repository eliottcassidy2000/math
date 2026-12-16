# Sharp shared CRT caps for all six prime gaps

The [sixth-gap-only replay](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) gives caps 29 and 31 for the shifts 3 and 6. If the **same start** has to clear **all six gaps**, the exact caps instead are **43 and 53**. It is essential to use one residue per prime across the entire span, not six independent covers.

Work in half-offsets, so an odd start (s) has marked candidate primes (s+2e) at the seven positions (e) below. The opposite parity is covered by 2. At odd prime (p), choosing (r) covers the half-offsets congruent to (r) if (s\equiv -2r\pmod p). A mask is legal iff it misses every marked half-offset.

| Shift | Marked half-offsets | Forbidden bank (all primes up to) | Minimum cap |
| --- | --- | --- | --- |
| 3 | 0, 3, 8, 18, 29, 32, 53 | 41 | 43 |
| 6 | 0, 6, 14, 27, 41, 47, 71 | 47 | 53 |

The binary incidence matrix has uncovered sites as columns and the legal masks as rows; rows of the same prime form a bucket, from which at most one row may be chosen. For any uncovered site, every completion must use one currently unused bucket's row covering that site. Branch on exactly those alternatives, and prune only when the sum of the maximum remaining coverage in each unused bucket is smaller than the number of remaining sites. This proves the replay is exhaustive and gives a reusable exact test with no independent sign or residue choices across gaps.

In either winning CRT class the forms for the seven endpoints are an admissible prime tuple: at primes listed in the CRT no form vanishes, and at any prime outside the CRT there are at most seven forbidden residues, strictly fewer than the prime. (The displayed winning replay uses every odd prime up to its cap, along with the odd-start condition.) Thus Dickson's conjecture would realize either packet infinitely often as seven genuinely consecutive primes. For sufficiently large starts every covered interior position exceeds its assigned divisor. The statement here is unconditional only about certificates and admissibility, not about prime occurrences or Gilbreath's conjecture.

```js
function cert(a,cap,find=true){
const E=[0];for(const b of [0,2,7,8,0,18])E.push(E.at(-1)+a+b);
const X=[];for(let j=1;j<E.at(-1);j++)if(!E.includes(j))X.push(j);
const P=[];for(let p=3;p<=cap;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const bank=P.map((p,i)=>Array.from({length:p},(_,r)=>({p,r,i,v:1<<i,a:[],m:0n})).filter(w=>!E.some(e=>e%p===w.r)).map(w=>{X.forEach((x,j)=>{if(x%p===w.r){w.a.push(j);w.m|=1n<<BigInt(j)}});return w}).filter(w=>w.a.length));
let live=X.map(()=>true),touch=X.map((_,j)=>bank.flat().filter(w=>w.a.includes(j)));
let n=0;function rec(remaining,u){
 n++;if(!remaining)return [];
 let max=0;for(let i=0;i<P.length;i++)if(!(u&(1<<i))){let z=0;for(const o of bank[i]){if(o.a.length<=z)continue;let t=0;for(const j of o.a)if(live[j])t++;if(t>z)z=t;}max+=z;}
 if(max<remaining)return null;
 let best=null;for(let j=0;j<X.length;j++)if(live[j]){const ops=touch[j].filter(w=>!(u&w.v));if(!ops.length)return null;if(!best||ops.length<best.length)best=ops;}
 if(find){for(const w of best)w.s=w.a.reduce((s,j)=>s+(live[j]?1:0),0);best.sort((a,b)=>b.s-a.s);}
 for(const w of best){const pr=w.a.filter(j=>live[j]);for(const j of pr)live[j]=false;const t=rec(remaining-pr.length,u|w.v);for(const j of pr)live[j]=true;if(t)return [[w.p,w.r],...t];}
 return null;
}return {E,c:rec(X.length,0),n};
}
for(const [a,lo,hi] of [[3,41,43],[6,47,53]]){
 const L=cert(a,lo), H=cert(a,hi);
 if(L.c||!H.c)throw Error('cutoff');
 const W=new Map(H.c);
 if(W.size!==H.c.length||H.c.some(([p,r])=>H.E.some(e=>e%p===r)))throw Error('illegal');
 for(let j=1;j<H.E.at(-1);j++)if(!H.E.includes(j)&&!H.c.some(([p,r])=>j%p===r))throw Error('uncovered');
 console.log({a,lo,hi,failedBranches:L.n,witness:H.c});
}
```
