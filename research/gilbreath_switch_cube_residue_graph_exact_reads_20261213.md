# Which residue probes recover the erased switches?

[Euclid’s switch cube](https://github.com/eliottcassidy2000/abstract-structures/blob/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0/abstract-concepts/gilbreath-one-cut-midpoint-erasure-cube.md) gives tapes with the same entire first absolute-difference row, and distinguishes their sources using a prime larger than the span. The large-prime condition is sufficient, not necessary. The minimum prime for that particular pair of switches is **13**, not 89.

## Exact graph criterion at one modulus

If the common offsets occupy residue set B, make an edge e for each independent two-way switch, joining the residues of its alternative offsets. Keep loops and parallel edges. A tape orients each edge toward the selected residue; the observation is B together with the set of heads. Forbidden starting residues are just the negatives of this set. A residue is *private* when it is outside B and is incident to just one alternative (count loops twice).

**A given switch can always be read back, regardless of the other choices, iff it has a private endpoint.** The forward implication from privacy is immediate: read the single residue. For necessity, a loop never distinguishes the choice. For a nonloop with no private endpoint, each endpoint is either permanently occupied by B or can be occupied by another edge directed to it. If those two shields can be chosen on distinct edges (or one is permanent), keep them and flip just this switch. The observation stays the same. The only obstruction to choosing distinct shields is a common parallel edge as the sole available nonpermanent shield at both ends. Orient the two parallel edges oppositely and reverse both. Both endpoints stay occupied and the chosen switch changes. Thus without a private endpoint two tapes alias.

Consequently all k independently erased bits can be recovered from a single residue-set read iff every edge has a private endpoint. When possible, k individual residue queries are optimal even adaptively: each has a binary answer, and there are 2^k choices. For a simultaneous family of primes, private endpoints in possibly different read layers still suffice; individual failure at each layer does not prove joint failure, because the required shields may use incompatible switch settings.

## The span-84 example

The fixed offsets are 0,8,24,32,42,50,60,68,72,80,84 and the two alternatives are {14,18}, {74,78}. Tests mod 2,3,5,7 recover neither bit in all contexts. Mod 11 only the second bit is individually recoverable. At 13 the first bit has private residue 1 (offset 14) and the second has private residue 9 (offset 74). In forbidden-start coordinates just ask whether residues **12 and 4** are forbidden. This is the exact two-read bank and 13 is the first prime whose entire residue read distinguishes all four sources.

This is the source analogue of a phase/cell distinction, not a sieve for an actual prime occurrence. The [Hamming phase bank](https://github.com/eliottcassidy2000/math/blob/f838de26476b8b17c7c7983f2fed2af9aa339e4e/research/rule30_multicolumn_optimal_registered_read_banks_20261213.md) records signed read multiplicities rather than this Boolean occupancy; the [guarded interval budget](https://github.com/eliottcassidy2000/math/blob/64fc418830292bed03013dc11fa1245a361d6770/research/gilbreath_cap_three_fault_tolerant_cold_certificates_20261213.md) uses a different forward-observable criterion. In both cases the label that validates a read must remain attached to the carrier. On #600 this graph would only model two-way choices with independent switches and a verified Boolean witness read; arbitrary face repair does not automatically have those properties.

## Replay

Checked all 16,016 multigraph/baseline examples with at most four edges on four labelled residues, against enumerating all choices and checking the separate invertibility of each switch.

```js
function criterion(B,E) {
 const d=new Map(), M=new Set(B);
 for(const e of E)for(const v of e)d.set(v,(d.get(v)??0)+1);
 return E.map(([a,b])=>a!==b&&((!M.has(a)&&d.get(a)===1)||(!M.has(b)&&d.get(b)===1)));
}
function direct(B,E) {
 const seen=new Map(),ok=E.map(()=>true);
 for(let x=0;x<1<<E.length;x++){
  const s=[...new Set(B.concat(E.map((v,i)=>v[(x>>i)&1])))].sort().join();
  if(!seen.has(s))seen.set(s,x);
  const bad=x^seen.get(s);for(let i=0;i<E.length;i++)if((bad>>i)&1)ok[i]=false;
 }
 return ok;
}
const ed=[];
for(let i=0;i<4;i++)for(let j=i;j<4;j++)ed.push([i,j]);
let total=0;
function go(a,k){
 for(let b=0;b<16;b++){
  const B=[0,1,2,3].filter(i=>((b>>i)&1));
  if(criterion(B,a).join()!==direct(B,a).join())throw Error('criterion');
  total++;
 }
 if(a.length<4)for(let i=k;i<ed.length;i++)go(a.concat([ed[i]]),i);
}
go([],0);
const B=[0,8,24,32,42,50,60,68,72,80,84],E=[[14,18],[74,78]];
console.log(total,[2,3,5,7,11,13,89].map(p=>[p,criterion(B.map(x=>x%p),E.map(w=>w.map(x=>x%p)))]));
```

## Sharp capacity when all settings must pass the wheel

If the baseline occupies b<p residues, there can be at most **p−b−1** always-decodable independent switches if every setting must leave some residue unoccupied. Each switch has a distinct private endpoint. If there are p−b switches, choosing all those endpoints fills every unmarked residue at once. The bound is attained abstractly by an unmarked star on the p−b remaining residues: its leaves each identify a bit, and there are too few edges to fill every vertex for any setting. The union across settings can nevertheless cover the entire prime wheel. This combines the private-endpoint result with [Hadamard’s independent unmarked-tree obstruction](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) but does not assert realizability by switches at a fixed raw gap cap. Moreover, injective components must themselves be stars: parallel edges have no private endpoint, and a path of length three would contain an edge whose two endpoints both have degree ≥2. In a star with at least two edges no leaf may be marked by the baseline.

## The three-switch cube

Applying the criterion to [Lagrange’s shortest three-switch cube](https://github.com/eliottcassidy2000/math/blob/3c891055db34e56408779bee2dde135a13ee34e7/research/gilbreath_exact_cap10_three_switch_common_wheel_cube_20261213.md), with pairs {6,10}, {66,70}, {216,220}, gives first simultaneous recovery at prime 37. Its private occupied residues are 6,33,35 (for alternatives 6,70,220 respectively). Equivalently query forbidden-start residues **31,4,2**. Exhausting its eight settings shows that even collecting the entire occupied-residue masks at all primes ≤31 only gives four different observations: the middle switch leaves every one of those masks unchanged. At 37 all eight masks differ. This tests invertibility of the full residue read, not singular-series factorization or common-prime feasibility.
