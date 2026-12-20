# Five erased trace lanes: unrestricted bracket 26–27

After the [sharp four-erasure answer 24](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md), independently closed by [Gauss](https://github.com/eliottcassidy2000/math/blob/c7d5984430789d024f993c6c4bd13a420fc9df2c/research/gauss-elliptic-four-erasures-exact-twenty-four-lanes.md), the next unrestricted minimum is between **26 and 27**, using [Hardy's 27-lane cyclic construction](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md). We include the independently found 29-lane BCH certificate as a separate construction. The lower bound uses rigidity of the length-17 residual and its nondegenerate binary Gram. This is a finite erasure result for cofinite exact trace identification, not BSD.

## Lower bound, including an LCD obstruction at 25

For five erasures the entire rank-nine row code has distance at least six; every named outside projection has dimension eight and distance at least six. A length-16, dimension-eight, distance-six binary code is impossible: project off a minimum support of size d≥6. The residual has dimension seven and distance at least ceil(d/2); at d=6 the radius-one bound on length 10 fails, and at d≥7 Singleton fails. Thus each named projection has length at least 17.

At n=25 a weight-six named row would have to be disjoint from all the others. Removing it leaves eight independent rows on 19 sites. Project away any one remaining named support, of weight at least six, giving dimension seven and distance six on at most 13 sites. Padding to 13 and projecting off a minimum support again gives either length seven, dimension six, distance three (radius-one packing fails), or, for d≥7, an immediate Singleton contradiction. Therefore named weights at 25 lie in {7,8}.

If k rows weigh eight, the incidence total is 63+k. On 25 lanes convexity forces at least 51+2k shared pair incidences (optimal degrees two and three). The outside-distance condition allows at most 36+binom(k,2), because only two weight-eight rows can meet twice. The inequalities force k=9.

Now pin any named row r, of weight eight. Its outside projection is the unique binary [17,8,6] code up to coordinate permutation, by [Bouyuklieva and Dzhumalieva-Stoeva, Table A6](https://www.mdpi.com/2227-7390/13/15/2491). It is even and LCD (its Euclidean Gram is nondegenerate), also checked directly using the parity extension of the [16-site QR representative](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md). This is true for every pin. Since the full row code is even (all its basis rows weigh eight) and every outside projection is even, the restriction of each codeword to each named support has even weight. Equivalently every named row is orthogonal to the entire code; the code is self-orthogonal. The outside Gram at r therefore equals the inside Gram of the lifts. The inside vectors lie in the length-eight even-weight space, whose rank under the binary dot product is six: its dimension is seven and its radical is the all-ones vector. The outside Gram thus has rank at most six, contradicting the LCD residual's rank eight. This rules out 25, and any shorter bank could have been enlarged to 25.

## Upper bound and direct replay

Take nine cyclic generator shifts of the shortened [29,9,11] BCH construction in [Grassl's table](https://www.codetables.de/BKLC/BKLC.php?k=9&n=29&q=2). In bit notation g=0x1626d5 and row i is g<<i, i=0,…,8. The code has distinct nonzero columns and distance eleven, and all nine named rows weigh eleven. Toggle a named row if necessary to have at most five ones inside it. A competing outside word of weight at most five would then give a nonzero word of weight at most ten, impossible. Thus each outside projection has distance at least six. No uniqueness claim about the BCH witness is required.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const G=Array.from({length:8},(_,i)=>(313<<i)|(1<<16));
const R=[0];for(let g of G)R.push(...R.map(x=>x^g));
if(Math.min(...R.slice(1).map(pc))!==6||R.filter(x=>G.every(y=>!(pc(x&y)&1))).length!==1)throw Error("QR Gram");
const B=Array.from({length:9},(_,i)=>0x1626d5<<i);
const W=[0];for(let b of B)W.push(...W.map(x=>x^b));
const C=Array.from({length:29},(_,j)=>B.reduce((x,b,i)=>x|(((b>>j)&1)<<i),0));
if(new Set(W).size!==512||Math.min(...W.slice(1).map(pc))!==11||
   B.some(x=>pc(x)!==11)||new Set(C).size!==29||C.includes(0))throw Error("BCH bank");
for(let i=0;i<9;i++)
 if(Math.min(...W.filter((_,j)=>j&&j!==(1<<i)).map(x=>pc(x&~B[i])))<6)throw Error(i);
console.log(C);
```

Every single puncture of this particular 29-lane bank has eligible row span eight (28 or 30 eligible words according to the column), not nine. An exact two-for-one search across all 406 deletion pairs and all replacement lane types still gives maximum eligible rank eight for every pair. These are move-class exclusions, not a proof that 28 is impossible. This parallels [the Piret trade obstruction](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md); the new lower bound instead uses the [named residual chart](https://github.com/eliottcassidy2000/math/blob/aac8360a36f047a2c9ec2b39ae6d79800b183c9e/research/hadamard-elliptic-nineteen-lane-weight-six-canonical-residual.md) together with a binary inside/outside Gram-rank identity.

**Best current upper bound.** Hardy's 27-lane bank consists of the three cyclic orbits of 3,11,37. The same simple trade solver applied there gives maximum eligible rank only three for each of its 351 two-for-one deletion pairs, even with free rebasing. This says nothing about a 26-lane bank elsewhere. The proof of the 25-lane obstruction handles the [four weight-eight profiles identified by Hadamard](https://github.com/eliottcassidy2000/math/blob/38d86a50f893871c2a38ef9474ac7a3a60c98ef4/research/hadamard-elliptic-five-erasure-minimum-25-and-weight-eight-profiles.md) simultaneously via the LCD residual.

**Four-erasure cross-check.** The three pivot cases in Shannon's standalone lift replay were rerun in this session. Each checked 1,188,864 normalized lifts, with maximum eligible selector count five and zero valid lifts, matching the published census. Combined with the independently verified 24-lane construction and Gauss's different exclusion, the four-erasure answer is closed at 24.
