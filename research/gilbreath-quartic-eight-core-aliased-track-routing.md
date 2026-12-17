# Duplicating old residue classes routes the new quartic track

Retain the [eight-track core](https://github.com/eliottcassidy2000/math/commit/6a4ae5ca05bd35865282086ccafb6d9a262a083f) D={0,2,6,8,30,32,36,38}, f(j)=j⁴+3j, base wheel {3,5,7,11}, and reserve prime 13. A duplicate of d means a distinct class mod 15015 congruent to d mod 1155; it is a distinct offset, not a duplicate mod the full wheel. The [sixty-class extension](https://github.com/eliottcassidy2000/math/commit/0b4a98db526845444478e3e062da0e71fd0845ff) shows how several classes can coexist around a named twelve-track start. Here we vary the aliases around the eight-track core.

**Exact equivalence.** A single duplicate makes its base class ineligible to rely on 13, regardless of the duplicate's 13-digit. Both offsets have the same divisibility at every one of the old primes; at 13 their residues differ, so if no old prime covers them, no single 13-residue can finish both. Conversely, if one old prime covers d, all thirteen aliases are covered. Consequently a class may be duplicated one time or twelve with exactly the same criterion. This is a literal use of the extra digit to preserve which old color owns an offset. No new prime-run or Gilbreath bound is claimed.

If all eight are duplicated, the core still stops at every intercept, but no genuinely new base residue can be added (finite wheel check below). If seven are duplicated, the omitted class completely determines the nearest new even offset, measuring span on the **eight core positions plus the new offset only**. The distant alias representatives are not included in that span. Exact counts of new full CRT classes and the unique nearest offsets are:

| Unduplicated core position | Number of extensions of new base residue | Nearest even offset by resulting span |
|---:|---:|---:|
| 0 | 126 | 60 (span 60) |
| 2 | 120 | 62 (span 62) |
| 6 | 144 | 66 (span 66) |
| 8 | 111 | 68 (span 68) |
| 30 | 144 | -30 (span 68) |
| 32 | 112 | -28 (span 66) |
| 36 | 114 | -24 (span 62) |
| 38 | 96 | -22 (span 60) |

## Replay

Enumerate the 224 core shifts, then reject any shift relying on 13 at a duplicated core class. For each intercept all remaining possible shifts supply an exact union of cylinders for one new track. Intersect these unions. Modulo 7 the quartic is a permutation, so 2145 base representatives suffice. Although the masks describe which offsets could be killed in each phase, there is no assumption that one can add any two allowable new classes together.

```js
const D=[0,2,6,8,30,32,36,38], P=[3,5,7,11,13],Q=15015;
const I=P.map(p=>new Set(Array.from({length:p},(_,x)=>(x**4+3*x)%p)));
const S=Array.from({length:Q},(_,s)=>s)
 .filter(s=>D.every(d=>P.some(p=>(s+d)%p===0)))
 .map(s=>({s,left:D.reduce((m,d,i)=>P.slice(0,4).some(p=>(s+d)%p===0)?m:m|1<<i,0),
  masks:P.map(p=>1<<((p-s%p)%p))}));
const H=Array.from({length:2145},(_,b)=>S.filter(({s})=>
 P.every((p,i)=>I[i].has(((s-b)%p+p)%p))));
function extensions(F){
 let A=Array.from({length:Q},(_,d)=>d).filter(d=>!D.includes(d%1155));
 for(const L of H){
  const U=[0,0,0,0,0];let seen=false;
  for(const a of L)if(!(a.left&F)){seen=true;for(let i=0;i<5;i++)U[i]|=a.masks[i];}
  if(!seen)throw Error("core fails");
  A=A.filter(d=>P.some((p,k)=>U[k]>>d%p&1));
 }
 return A;
}
if(S.length!==224||extensions(255).length!==0)throw Error("saturation");
const rows=D.map((d,i)=>{
 const A=extensions(255^(1<<i)), ev=A.flatMap(x=>x%2?[x-Q,x+Q]:[x,x-2*Q]);
 const span=x=>Math.max(38,x)-Math.min(0,x);
 const best=Math.min(...ev.map(span));
 return [d,A.length,best,ev.filter(x=>span(x)===best)];
});
if(JSON.stringify(rows)!=="[[0,126,60,[60]],[2,120,62,[62]],[6,144,66,[66]],[8,111,68,[68]],[30,144,68,[-30]],[32,112,66,[-28]],[36,114,62,[-24]],[38,96,60,[-22]]]")
 throw Error("nearest extensions");
```
