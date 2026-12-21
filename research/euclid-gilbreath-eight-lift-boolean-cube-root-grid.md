# A Boolean cube compresses the eight-lift placement to 3778

Use the same eight nine-prime charts as [Gauss's 4×2 grid](https://github.com/eliottcassidy2000/math/blob/1bee299d36b5428626061aefa6c120cebb5641e7/research/gauss-gilbreath-eight-lift-four-by-two-root-grid.md), but require the eight roots to be the subset sums of three integers. The sharp root span in this **2×2×2 class** is **3696**, with generators **420, 798, 2478** (up to reindexing the axes). Including the 82-position last interval gives total span **3778**, versus 10918 in the 4×2 class. No unrestricted optimum is claimed.

Sorted root offsets are 0,420,798,1218,2478,2898,3276,3696. Exactly eight assignments survive the full wheel:
```
21345670  23145670  61345270  63145270  70426135  70426315  70526134  70526314
```
In that order their allowed phase counts are
```
32133024000  80289792000  15550920000  48201753600
32133024000  80289792000  15550920000  48201753600
```
The best density is attained by 23145670 and its reflection 70426315. For the first, one explicit phase is 207718332879744427783897051 modulo 557940830126698960967415390. Chart ID bit j selects offset 10+30j+2·bit; every chart also uses mandatory C={0,22,30,52,60,82}.

## Why the finite cutoff is exact

Orient the axes positively by swapping endpoints and translate the smallest root to zero. Sort the generators. All roots have the same parity, hence the generators are even. Modulo 3 the mandatory C occupies two classes; modulo 7 it occupies *six*. Any two distinct root classes at either prime would fill the entire wheel there. Thus **each generator is a multiple of 42**. Distinct chart intervals are disjoint exactly when sorted roots differ by at least 84, since they span 82 and roots have even differences. (Smaller gaps put a chart start inside the preceding chart interval.)

Scan positive triples in units of 42 with sum at most 88. Test the mandatory offsets before assigning any of the eight optional charts. Only nine triples survive all primes through 71:
```
420,798,1050  ->  0
630,798,1092  ->  0
168,378,2310  ->  0
420,798,1722  ->  0
420,1218,1428  ->  0
420,1050,2016  ->  0
420,1386,1680  ->  0
420,630,2478  ->  0
420,798,2478  ->  8
```
The last column counts assignments actually passing the full wheel. The proof discards a partial assignment immediately if its used offsets exhaust a prime, which no continuation can undo. Larger primes than 71 cannot be exhausted by 72 retained positions.

```js
const C=[0,22,30,52,60,82];
const P=[5,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const bits=(L,p)=>L.reduce((m,v)=>m|(1n<<BigInt(v%p)),0n);
for(let T=6;T<=88;T++)for(let a=2;3*a<=T;a++)for(let b=a+2;2*b+a+2<=T;b++){
 const c=T-a-b;
 const R=[0,a,b,a+b,c,a+c,b+c,T].sort((a,b)=>a-b).map(i=>42*i);
 if(R.some((r,i)=>i&&r-R[i-1]<84))continue;
 const lin=P.map(p=>(1n<<BigInt(p))-1n);
 const base=P.map(p=>bits(R.flatMap(r=>C.map(v=>v+r)),p));
 if(base.some((m,j)=>m===lin[j]))continue;
 const M=P.map(p=>R.map(r=>Array.from({length:8},(_,k)=>
  bits([0,1,2].map(j=>r+10+30*j+2*((k>>j)&1)),p))));
 const found=[];
 function visit(i,U,S,w){
  if(i===8){found.push(w);return;}
  for(let k=0;k<8;k++)if(!(U&(1<<k))){
   const N=S.map((v,j)=>v|M[j][i][k]);
   if(N.every((v,j)=>v!==lin[j]))visit(i+1,U|(1<<k),N,w+k);
  }
 }
 visit(0,0,base,"");console.log([42*a,42*b,42*c],found);
}
```

For conditional consecutive-prime attainment, all 72 marked positions lie in the interval [0,3778]. There are 1890 even offsets, so **1818** skipped offsets. Assign each a distinct prime guard larger than the span, using CRT and the displayed admissible wheel phase. This ensures no guard removes a retained position. Dickson then gives the 72 simultaneous primes on the remaining common progression. The shorter cube is an exact placement result, not an observed 72-prime run.

## A compressed guard panel on the optimal cube

Fix chart order 23145670 and the displayed phase modulo the primorial through 71. That base wheel already makes 1405 of the 1818 skipped positions composite. Of the remaining 413, the deterministic greedy panel below handles 365 using 110 distinct guard primes below 1889, and assigns the remaining 48 one prime each. Thus **158 added primes through 2273 suffice**. No optimality is claimed: the sum of the best per-prime capacities gives the unconditional lower bound **102 added primes** for this fixed chart order and base phase. Capacities for primes >1889 are at most one, because two even offsets congruent at such a prime would differ by at least twice the prime, beyond the span. The count 102 is a capacity bound, ignoring overlaps between guards.

To reproduce the upper bound, compute the 413 skipped offsets for which no prime through 71 divides the phase plus offset. For each prime p=73,…,1889 and each residue r, allow the group of those offsets congruent to r only if no retained offset is congruent to r. Repeatedly pick the group covering the largest number of still-uncovered offsets, as long as it covers at least two; break ties by smaller prime, then by residue's first appearance in the original sorted hole list. Set the start to −r mod p and remove that prime from further choices. Finish by using the first 48 primes above 1889, one per remaining hole. No selected form is affected. For the lower bound sort each prime's largest safe group size (adding unit capacities as needed) and find the first prefix with sum at least 413; any valid panel covers at most the sum of the capacities of its members. This certifies compositeness of every omitted position on one progression but still needs simultaneous primality of the 72 retained positions.
