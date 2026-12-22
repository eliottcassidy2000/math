# Actual-prime cap13 maximal word excluded below 2.37687×10^37

The [exact cap13 159-cell upper and unique reversal pair](littlewood-gilbreath-cap-thirteen-exact-159-unique-reversal.md) reduces the largest possible run to two raw tapes. Here the full prime offsets of BOTH tapes are tested at a substantial finite starting-height bound, not just for all-prime-admissibility. **Unconditionally, every actual run with starting prime below 23,768,741,896,345,550,770,650,537,601,358,310,000 has length at most 158**, under participating half-gap cap13. The separate [scan through one billion](littlewood-gilbreath-caps-eleven-through-fifteen-consecutive-primes-billion.md) actually saw only 9.

Use the explicit tape from the preceding note and its reversal. For each orientation mark the ordinary prime offsets 2·cumulative half-gaps, including zero. The 89-wheel modulus including 2 is M=23768741896345550770650537601358310. Each orientation has exactly 388800 compatible odd starting residues. The smallest positive phase in either orientation is 56717211305414284471633034869 (reverse); already this excludes all 159 runs below that phase, except for small prime starts checked separately.

For all starts 0<x<1000M enumerate r+kM, 0<=k<1000, for every marked residue r. Rather than materialize 388,800,000 candidates per orientation, compute permitted k congruences at 97, using the actual phase r, and then filter these k's modulo successive primes. CRT is used only for the first small-prime bank; the subsequent sieve operates on the same candidate integers. Exact survivor counts:

|prime|forward|reverse|
|---|---:|---:|
|97|52107338|52106817|
|101|8766675|8767803|
|103|1445518|1447870|
|107|325253|325216|
|109|59742|59525|
|113|11653|11636|
|127|2186|2163|
|131|472|461|
|137|124|125|
|139|35|25|
|149|9|8|
|151|3|2|
|157|3|1|
|163|1|1|
|167|0|1|
|173|0|0|

All phases below 1000M are excluded by prime 173. For starting primes >173 these local divisors are necessarily proper. Starting primes <=173 are handled by direct trial division through 10000, maximum1. There is no assumption that the candidates are prime or consecutive, so rejecting this necessary condition is sufficient. This finite arithmetic exclusion does not prove every possible starting height, and it does not bound other caps or other rows.

### Replay (standalone JavaScript)

```js
let g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12],K=1000;
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true};
for(let rev of [0,1]){
 if(rev)g=g.slice().reverse();let off=[0];for(let d of g)off.push(off.at(-1)+2*d);
 let M=2n,R=[1n];for(let p=3;p<=89;p+=2)if(prime(p)){let m=BigInt(p),bad=new Set(off.map(z=>(p-z%p)%p)),good=Array.from({length:p},(_,i)=>i).filter(i=>!bad.has(i));let inv=1n;while(M*inv%m!==1n)inv++;R=R.flatMap(r=>good.map(s=>r+M*(((BigInt(s)-r)*inv%m+m)%m)));M*=m}
 if(R.length!==388800||M!==23768741896345550770650537601358310n)throw Error("wheel");
 let ps=[];for(let p=97;p<=173;p+=2)if(prime(p))ps.push(p);
 let rows=ps.map(p=>{let bad=new Uint8Array(p);for(let z of off)bad[(p-z%p)%p]=1;let m=Number(M%BigInt(p)),good=Array.from({length:p},(_,r)=>Array.from({length:p},(_,k)=>k).filter(k=>!bad[(r+m*k)%p]));return {p,m,bad,good}});
 let count=Array(rows.length).fill(0);
 for(let r of R){let row=rows[0],ks=[];for(let k0 of row.good[Number(r%BigInt(row.p))])for(let k=k0;k<K;k+=row.p)ks.push(k);count[0]+=ks.length;
 for(let j=1;j<rows.length&&ks.length;j++){let {p,m,bad}=rows[j],s=Number(r%BigInt(p));ks=ks.filter(k=>!bad[(s+m*k)%p]);count[j]+=ks.length}}
 if(count.at(-1)!==0)throw Error("survivor");
 console.log({rev,limit:String(M*BigInt(K)),counts:ps.map((p,i)=>[p,count[i]])})
}
```
