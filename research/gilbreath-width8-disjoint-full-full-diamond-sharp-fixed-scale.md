# A sharp disjoint width-eight diamond on the fixed 210 scale

Start from the common width-eight prefix (50,10) repeated four times, then eight copies of 210. In the two following blocks take full masks, and restrict all new gaps to multiples of 210. In this fixed-scale submodel the cheapest two-block diamond with **disjoint interiors** has largest gap **14,280**. Its two paths in units of 210 are
```
   eight 9s, then eight 68s;
   eight 22s, then eight 55s.
```
Both rejoin exactly at 616·210 beyond the prefix. Each has fifteen interior cells, and the thirty are distinct; the earlier prefix is shared and all gaps are positive. Both branches more than double the preceding mark at each new seam, so the prescribed local depth-eight first hits hold. The union of all 48 stored addresses is wheel-admissible. One block never suffices in this submodel, since its endpoint determines its full gap uniquely.

This is a finite exact cap only for the stated prefix, two full blocks, and 210 divisibility. It is not a claim of optimality among mixed masks or variable scales. Contrast two alternating-ending branches: they *necessarily* share the penultimate address, because the last gap on both is the same fixed filler. This forbids disjoint interiors regardless of how long they take to rejoin if both finish on a filler.

## Replay

Divide the new full gaps by 210. Any two branches of equal total advance can be written (E,F) and (E+d,F−d), with d>0 after ordering. The first step after the common prefix needs E≥3. The stricter final doubling condition is F≥2E+3d+1, and the largest new gap is F. Scan all triples through the witnessed F=68. All larger primes than 48 have an omitted residue automatically.

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const pre=[0,50,60,110,120,170,180,230,240,
 ...Array.from({length:8},(_,i)=>450+210*i)];
function walk(e,f){
 let x=0; return Array.from({length:16},(_,i)=>x+=i<8?e:f);
}
const result=[];
for(let F=1;F<=68;F++){
 const ok=[];
 for(let E=3;E*2+3<F;E++)for(let d=1;2*E+3*d<F;d++){
   const a=walk(E,F),b=walk(E+d,F-d);
   if(a.at(-1)!==b.at(-1)||a.slice(0,-1).some(x=>b.slice(0,-1).includes(x)))continue;
   const u=new Set([...pre,...a.map(x=>1920+210*x),...b.map(x=>1920+210*x)]);
   if(u.size!==48)throw Error("shared interior");
   if(P.every(p=>new Set([...u].map(x=>x%p)).size<p))ok.push([E,d]);
 }
 if(ok.length){result.push([F,ok]);break;}
}
if(result[0][0]!==68||!result[0][1].some(([e,d])=>e===9&&d===13))throw Error(JSON.stringify(result));
```

This is an admissible synthetic shared-origin construction, not a realization by consecutive primes. The physical address test uses the same endpoint bookkeeping as the [recombining diamonds](https://github.com/eliottcassidy2000/math/blob/7fae4d2c17d452a83af037dd5496ab5e7b52e87a/research/ramanujan-gilbreath-shared-origin-recombining-diamonds.md), but now forbids early intersection outright.
