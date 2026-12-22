# Exact 31-prime fresh-guard budget for Euclid's cap-eleven 135-cell tape

This is an adjacency-side sharpening of [Euclid's 135–159 bracket](https://github.com/eliottcassidy2000/math/commit/1b1e4ab9b01d950b1cc8b08eb45accadba3a252a). Fix all his chosen missed residue phases through 139, in the normalized half-gap coordinate. The displayed residual list contains **66** slots (not 56); recomputation from the 139 marked sites confirms exactly those 66. This small count correction does not affect the admissible lower bound or the upper certificate.

**Theorem.** Exactly 31 additional distinct guard primes suffice, and 30 cannot suffice, for the fixed small-prime phases. All 31 can be chosen between 149 and 557. No marked site is destroyed. This reduces the new-guard budget from one per slot to two-per-prime plus four triple guards. The resulting actual consecutive-prime existence remains conditional on Dickson.

## Data and replay

The raw half-gaps are
```
10,3,2,6,10,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8
```
Fixed missed half-offset classes (p,q):
```
[[3,2],[5,4],[7,4],[11,5],[13,12],[17,16],[19,7],[23,18],[29,4],[31,29],[37,29],[41,33],[43,33],[47,6],[53,36],[59,35],[61,6],[67,28],[71,5],[73,26],[79,22],[83,33],[89,23],[97,16],[101,1],[103,88],[107,25],[109,29],[113,26],[127,7],[131,41],[137,20],[139,37]]
```
The residual slots are
```
3,30,40,55,57,58,61,72,108,111,145,163,166,190,196,211,213,226,240,255,268,283,300,310,321,328,336,351,358,408,421,447,457,471,477,483,490,498,546,580,582,583,630,637,657,660,661,666,673,702,723,741,757,793,796,810,813,825,826,840,876,882,898,931,945,955
```
New guard classes (p,q, matched residual slots):
```
[149,30,[30,328,477]]
[173,111,[111,457,630]]
[181,40,[40,583,945]]
[193,3,[3,196,582]]
[281,190,[190,471]]
[269,255,[255,793]]
[313,108,[108,421]]
[163,158,[321,810]]
[179,124,[661,840]]
[211,61,[61,483]]
[271,118,[660,931]]
[233,24,[490,723]]
[349,98,[447,796]]
[449,57,[57,955]]
[251,72,[72,825]]
[383,358,[358,741]]
[503,163,[163,666]]
[431,226,[226,657]]
[307,268,[268,882]]
[283,27,[310,876]]
[151,58,[58,813]]
[157,9,[166,637]]
[367,213,[213,580]]
[547,351,[351,898]]
[197,14,[211,408]]
[293,240,[240,826]]
[263,20,[283,546]]
[443,55,[55,498]]
[557,145,[145,702]]
[373,300,[300,673]]
[421,336,[336,757]]
```
The four triple groups plus 27 pair groups partition all 66 slots. Each new prime occurs once. The selected residue classes avoid all marked half-offsets. Set the actual start to s=-2q mod p for each chosen prime, and s odd. CRT gives a progression; for sufficiently large starts the guarded intervening odd positions are composite. Every other odd-prime residue obstruction remains absent because the original tape is all-prime-admissible and the selected residues protect the marks. Dickson then conditionally makes all 139 marked linear forms prime simultaneously. This is not an unconditional prime witness.

## Lower bound, no optimizer trust needed

For p>960 a residue covers at most one residual slot. Exhaustively enumerate primes 140<=p<=960 and every residue avoiding all marked offsets. There are exactly 274 usable two-slot classes and eight usable three-slot classes, none larger. The triple list is
```
[149,30,[30,328,477]]
[149,51,[498,796,945]]
[149,61,[61,657,955]]
[157,111,[111,268,582]]
[173,111,[111,457,630]]
[181,40,[40,583,945]]
[193,3,[3,196,582]]
[281,55,[55,336,898]]
```
Only six distinct primes offer triples; the 157 and 173 triples share slot 111, so six disjoint three-slot classes at six distinct primes are impossible. A 30-guard cover of 66 slots would need at least six triples. Since there are at most six, it would need exactly six, no overlapping slots, and every remaining class a pair. This contradicts the shared slot. Therefore at least 31 are required, and the table attains it.

Minimal replay in JS (arrays above called gaps, fixed, residual, selected):
```
const off=[0]; for(const g of gaps)off.push(off.at(-1)+g);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q!==0);
const marked=new Set(off);
const rem=Array.from({length:961},(_,i)=>i).filter(x=>!marked.has(x)&&!fixed.some(([p,q])=>x%p===q));
if(rem.join()!=residual.join()||rem.length!==66)throw Error('residual');
const c=[];
for(let p=140;p<=960;p++)if(prime(p)){
 const bad=new Set(off.map(x=>x%p)),v=new Map();
 for(const x of rem)if(!bad.has(x%p)){const q=x%p; if(!v.has(q))v.set(q,[]);v.get(q).push(x);}
 for(const [q,g] of v)if(g.length>=2)c.push([p,q,g]);
}
if(c.filter(r=>r[2].length===2).length!==274||c.filter(r=>r[2].length===3).length!==8||c.some(r=>r[2].length>3))throw Error('census');
if(new Set(c.filter(r=>r[2].length===3).map(r=>r[0])).size!==6)throw Error('triple primes');
if(new Set(selected.map(r=>r[0])).size!==31||selected.some(([p,q])=>!prime(p)||off.some(x=>x%p===q))||rem.some(x=>!selected.some(([p,q])=>x%p===q)))throw Error('certificate');
```

## Archive splices

* [July flip-rank balanced-cut failure](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): counting available pairs is weaker than a named rainbow system; the six nominal triple primes lose one unit precisely to a shared site.
* [March generalized Zeckendorf/Jacobsthal matchings](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc): use a disjoint named decomposition instead of an overlaid cover. Here four length-three packets and 27 length-two packets form a literal tiling of the residual register.
* [July degree-five factorial-moment covering certificate](https://github.com/eliottcassidy2000/math/commit/f9a75054e551954d96a5effaaa63f94f469a5dfd): an overlap term breaks a barely-attainable scalar bound. Here just one mandatory hyperedge intersection defeats the otherwise conceivable 30-guard perfect saturation.
* The earlier [cap-144 rainbow hyperedge exclusion](https://github.com/eliottcassidy2000/math/commit/a9d3265536faf022e187c58bce7e9175977f0059) gives the direct archive mechanism; the new 135-cell tape has a different residual graph and exact 31-guard optimum.

Changing the fixed phases through 139 could further improve the total guard count; the theorem does not claim a global optimum over those phases or improve the 135–159 admissible run bracket itself.
