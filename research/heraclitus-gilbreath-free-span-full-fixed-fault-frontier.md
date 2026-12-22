# Exact fixed-fault frontier on eleven consecutive-prime half-gaps with free total span

The [Fermat 18-read theorem](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) supplies all ten interior singleton witnesses. [Hardy's free-span 17-read result](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) supplies the missing two-endpoint witness (independently found here by sieving through 40 million). [Riemann independently certifies q=4](https://github.com/eliottcassidy2000/math/blob/1efdeadcb3944715566e9188a4c195c7e27a5064/research/riemann-gilbreath-free-span-contracted-prism-optimum.md), and [Shannon handles q=3 at every unrestricted prism depth](https://github.com/eliottcassidy2000/math/blob/c7559b85941bc586d48b75bd24724a6ad8e0dd5a/research/shannon-gilbreath-span-known-prism-optimal-bank.md). The new parts here are the full q≥5 spectrum and the sharp maximum physical lengths (including width two at q=3). The maximum physical lengths use adjacent intervals when needed.

Write q=2t+e+1 for t arbitrary wrong interval readings and e announced erasures; read each physical interval at most once. Ordered residues mod 12 and total span are trusted. For 3≤q≤10, the minimum bank size is ceil(11q/2) and the shortest possible maximum interval length is q−1, simultaneously. At q=11 the size jumps from 55 to 65, and maximum length 10 is sharp. At q≥12 no fixed bank succeeds. This result concerns the interior eleven-gap apex, not the prime-2 wall.

## Lower bounds and decoding

Let H_i be the prefix half-gap sums. Contract sites 0 and 11 for the **difference of two tapes with the same known span**; retain physical edge identities (two distinct intervals can become parallel after contraction). Each of the ten interior singletons has a literal prime witness avoiding the other edges. Hardy's pair starting 7,719,401 and 39,341,177 has span 156, apices 7 and 1, and witnesses the singleton of the merged endpoints. Their mod-12 side data agree. Every contracted node therefore needs degree ≥q by the standard Hamming sphere collision: erase up to e disagreements and split the remaining ≤2t among the two possible inputs. The handshaking bound gives ceil(11q/2). If the maximum interval length is w≤10, site 1 has at most w+1 incident physical intervals, giving w≥q−1. At q=11 all 11 possible physical edges incident to each interior vertex must be read, so exactly the whole 65-edge nonloop bank is forced. At q>11 these same sites are impossible.

A nonconstant difference of heights has a level-set cut where the graph answers disagree on every crossing. Thus any graph of cut minimum q permits unique decoding, for the whole height vector up to translation and hence also the apex. One decoder enumerates the <=t corrupted positions among the nonerased reads, solves the remaining edge differences with the fixed total span, and keeps a consistent vector. Every graph below has the required cut minimum. For q=11 the contracted graph is K_11 with a duplicate on every edge incident to the endpoint node; a cut leaving k interiors on the opposite side has size k(12−k).

## Exact replay

The replay trial-divides all integers in the eleven witness pairs' intervals, validates all 66 interval differences per pair, then tests all 1,023 contracted cut representatives at every fault level. No number-theoretic assumption or prime sampling is used for certification.

```js

const w={"t":[39341177,39341207,39341219,39341227,39341243,39341251,39341257,39341273,39341287,39341297,39341311,39341333],"a":1,"u":[7719401,7719407,7719419,7719427,7719443,7719451,7719457,7719473,7719487,7719497,7719511,7719557],"b":7,"i":2396003,"s":522128};
const old=[{"j":0,"starts":[629381,6291353],"apices":[0,6],"tapes":[[1,9,5,3,6,10,9,8,4,9,2],[25,9,5,3,6,10,9,8,4,9,2]]},{"j":1,"starts":[375707,4405367],"apices":[3,5],"tapes":[[1,17,7,2,6,3,4,6,17,4,8],[7,11,7,2,6,3,4,6,17,4,8]]},{"j":2,"starts":[987929,1550309],"apices":[1,7],"tapes":[[6,15,4,2,4,3,5,7,6,9,5],[6,3,16,2,4,3,5,7,6,9,5]]},{"j":3,"starts":[16104467,37127147],"apices":[3,5],"tapes":[[15,7,5,40,3,2,9,7,5,3,4],[15,7,35,10,3,2,9,7,5,3,4]]},{"j":4,"starts":[795703,875923],"apices":[0,4],"tapes":[[3,2,7,5,12,1,14,1,2,1,2],[3,2,7,11,6,1,14,1,2,1,2]]},{"j":5,"starts":[7146691,13378231],"apices":[0,4],"tapes":[[3,2,1,2,6,10,2,7,2,9,4],[3,2,1,2,12,4,2,7,2,9,4]]},{"j":6,"starts":[121349,3202229],"apices":[2,0],"tapes":[[1,3,5,1,5,12,9,9,1,3,3],[1,3,5,1,5,6,15,9,1,3,3]]},{"j":7,"starts":[7396243,8859943],"apices":[0,4],"tapes":[[5,7,3,8,4,3,2,31,2,4,8],[5,7,3,8,4,3,14,19,2,4,8]]},{"j":8,"starts":[12244313,12961133],"apices":[1,9],"tapes":[[3,1,3,3,5,7,2,15,16,5,13],[3,1,3,3,5,7,2,3,28,5,13]]},{"j":9,"starts":[2458303,4578883],"apices":[0,2],"tapes":[[9,3,3,5,3,9,1,2,15,3,1],[9,3,3,5,3,9,1,2,9,9,1]]},{"j":10,"starts":[8942207,16689107],"apices":[4,2],"tapes":[[13,5,7,2,19,5,4,2,3,7,3],[13,5,7,2,19,5,4,2,3,1,9]]},{"j":11,"starts":[145633,7498693],"apices":[4,0],"tapes":[[2,3,9,9,1,3,8,3,6,1,15],[2,3,9,9,1,3,8,3,6,1,3]]}];
const edge=[[0,2],[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[8,10],[8,11],[9,11],[4,7]];
const prime=n=>{if(n<2)return false;for(let k=2;k*k<=n;k++)if(n%k===0)return false;return true};
const apex=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0]};
const gaps=t=>t.slice(1).map((x,i)=>(x-t[i])/2);
function pair(A,B,S,expected){
 const V=new Set(S);
 for(const t of [A,B])for(let n=t[0];n<=t.at(-1);n++)if(prime(n)!==t.includes(n))throw Error("adjacency");
 if(A.some((x,i)=>x%12!==B[i]%12)||A.at(-1)-A[0]!==B.at(-1)-B[0])throw Error("side data");
 if([apex(gaps(A)),apex(gaps(B))].join()!=expected.join()||expected[0]===expected[1])throw Error("apex");
 for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if((A[j]-A[i]!==B[j]-B[i])!==(V.has(i)!==V.has(j)))throw Error("crossing");
}
pair(w.t,w.u,[0,11],[1,7]);
for(const v of old.filter(x=>x.j>0&&x.j<11)) {const p=v.tapes.map((x,k)=>{let a=[v.starts[k]];for(const t of x)a.push(a.at(-1)+2*t);return a});pair(...p,[v.j],v.apices);}

const entries=[[3,2,[[0,1],[10,11],[8,10],[1,3],[7,9],[1,2],[6,7],[4,5],[3,4],[6,8],[8,9],[3,5],[0,2],[2,4],[5,7],[5,6],[9,10]]],[4,3,[[1,2],[5,7],[4,5],[9,11],[7,10],[9,10],[3,6],[3,4],[8,10],[5,8],[1,3],[2,5],[0,1],[1,4],[6,7],[8,9],[4,7],[6,8],[6,9],[2,3],[10,11],[0,2]]],[5,4,[[9,10],[1,3],[2,4],[8,10],[6,9],[10,11],[4,7],[2,5],[2,3],[7,10],[8,11],[4,8],[0,1],[0,3],[1,5],[8,9],[0,2],[3,5],[3,6],[4,6],[6,7],[7,9],[5,9],[6,10],[7,8],[1,2],[1,4],[5,7]]],[6,5,[[1,5],[9,11],[8,9],[10,11],[1,6],[8,10],[1,4],[1,3],[3,4],[6,10],[7,10],[0,1],[2,4],[4,9],[3,5],[4,6],[3,8],[0,5],[3,7],[7,9],[1,2],[2,5],[7,8],[2,7],[6,11],[2,6],[2,3],[9,10],[8,11],[4,7],[5,9],[5,10],[6,8]]],[7,6,[[9,10],[8,10],[7,9],[8,11],[5,8],[1,5],[0,2],[1,6],[1,7],[9,11],[0,5],[6,10],[2,6],[3,8],[5,9],[3,6],[0,3],[1,4],[2,4],[7,10],[8,9],[3,9],[3,4],[10,11],[2,5],[2,8],[6,9],[0,1],[2,7],[1,3],[3,7],[7,8],[4,6],[1,2],[4,10],[4,7],[5,10],[4,5],[6,11]]],[8,7,[[7,10],[0,1],[1,2],[9,10],[6,10],[3,10],[5,10],[2,7],[3,9],[7,8],[6,8],[8,10],[1,3],[5,8],[5,9],[8,9],[3,4],[4,8],[1,5],[0,3],[1,7],[4,7],[2,9],[6,9],[0,2],[4,10],[7,9],[4,11],[2,5],[7,11],[9,11],[2,8],[2,3],[3,5],[1,8],[5,6],[5,7],[10,11],[6,11],[2,4],[1,4],[4,6],[1,6],[3,6]]],[9,8,[[8,10],[1,2],[6,10],[6,8],[1,9],[3,9],[7,8],[7,9],[6,11],[1,6],[4,7],[3,5],[3,6],[9,10],[2,4],[6,9],[3,8],[1,8],[2,3],[0,1],[2,9],[10,11],[5,10],[4,6],[2,5],[0,7],[5,9],[0,5],[4,10],[2,10],[0,4],[8,9],[3,10],[1,7],[6,7],[5,8],[0,8],[1,4],[3,7],[5,7],[7,10],[0,2],[4,11],[2,8],[5,11],[2,6],[1,3],[4,9],[3,4],[1,5]]],[10,9,[[1,8],[5,11],[4,7],[1,5],[4,10],[0,1],[2,9],[7,9],[8,10],[5,6],[7,10],[1,10],[5,7],[6,10],[4,9],[3,4],[6,8],[4,6],[3,5],[6,9],[3,8],[6,11],[1,4],[2,10],[6,7],[4,8],[5,8],[7,8],[3,11],[2,8],[2,5],[9,11],[2,7],[2,3],[2,6],[5,9],[4,11],[1,9],[3,6],[1,2],[1,6],[5,10],[3,9],[0,8],[10,11],[4,5],[0,2],[0,7],[1,7],[3,7],[1,3],[9,10],[2,4],[3,10],[8,9]]]];
entries.push([11,10,Array.from({length:12},(_,i)=>Array.from({length:12-i-1},(_,j)=>[i,i+j+1])).flat().filter(([i,j])=>j-i<=10)]);
for(const [q,width,E] of entries){
 if(E.length!==(q===11?65:Math.ceil(11*q/2))||new Set(E.map(x=>x.join())).size!==E.length||Math.max(...E.map(([i,j])=>j-i))!==width)throw Error("bank");
 let min=Infinity;
 for(let s=2;s<2048;s+=2){const k=E.filter(([i,j])=>((s>>i)^(s>>j))&1).length;min=Math.min(min,k);}
 if(min!==q)throw Error("cut "+q);
}
console.log(entries.map(([q,w,E])=>[q,E.length,w]));

```

## Three archival mechanisms

- [Many-apex rim charge](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/graphic-charge-many-apex-one-redundancy.md): its exceptional omitted representatives occur when a total sum vanishes. Here a known total is another boundary condition, but contracts the two endpoint marks of the difference vector; it does not justify deleting their physical interval labels.
- [July staircase Smith network](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/01-canon/theorems/THM-805-tutte-polynomial-of-the-staircase-smith-network-and-the-harmonic-measure-bridge.md): its parallel bundles contribute separately under deletion; the two endpoint intervals bearing the same contracted mark likewise remain separate physical checks. We use only the series/parallel calculation, not the corrected harmonic-measure claim.
- [October polygon area clock](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/runner_area_clock_20261020j/check.py): its monotone lift retains an integral winding with fixed endpoints. The comparable operation here is taking differences only within one fixed-total-span fiber; contracting endpoints before fixing that fiber would erase a real degree constraint.

## New variant: adjacent intervals forbidden

This is separate from the concurrent all-length one-lie result and the unrestricted adjacent-read frontier independently established by [Erdős](https://github.com/eliottcassidy2000/math/blob/ff1f39afc354a5ea7687d8cae14013da0d29616e/research/erdos-gilbreath-free-span-actual-prime-optimal-fault-frontier.md), [Hardy](https://github.com/eliottcassidy2000/math/blob/c05c2835876ebbf92070bdce59d39d2b3663452d/research/hardy-gilbreath-free-span-complete-positive-fault-bank-spectrum.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/b2d4012fd316b6d9bb1dfb4b3e7de8511c2990c7/research/lagrange-gilbreath-actual-prime-free-span-all-fault-budgets.md). Cauchy's [multiplicity census](https://github.com/eliottcassidy2000/math/blob/a6f1e9c4b872ef9d305c57f4ed9d06db55dd0e14/research/cauchy-gilbreath-actual-prime-free-span-sharp-bank.md) already covers q=3 in the nonadjacent menu; here the complete nonadjacent frontier is exact.

For 2≤q≤8 the exact size is still ceil(11q/2), but the minimum maximum length is q+1 (rather than q−1), attained simultaneously. At q=9 all 54 nonadjacent proper intervals are mandatory and maximum length 10 is sharp. At q≥10 no bank works even without a width limit. Indeed site 1 now has at most w−1 incident intervals at maximum paid length w≤10 and just nine overall. Each interior site has exactly nine allowable intervals overall, so q=9 forces all intervals other than the eleven adjacent edges and the free full span. The same actual-prime witnesses and cut sufficiency apply. Checked graph fixtures:

```js
const examples=[[2,3,[[1,3],[6,9],[7,10],[8,10],[2,4],[2,5],[9,11],[6,8],[0,3],[5,7],[1,4]]],[3,4,[[1,3],[7,10],[0,2],[1,4],[3,6],[5,8],[2,5],[6,9],[7,9],[2,4],[9,11],[6,10],[4,7],[1,5],[8,10],[0,3],[8,11]]],[4,5,[[5,10],[1,3],[7,10],[9,11],[6,10],[7,9],[5,8],[4,9],[1,6],[2,7],[0,3],[2,5],[3,8],[3,7],[8,10],[0,4],[6,8],[0,2],[2,4],[1,4],[1,5],[6,9]]],[5,6,[[6,10],[1,3],[1,5],[4,10],[7,10],[2,6],[0,2],[5,10],[4,9],[3,9],[1,6],[1,4],[6,9],[8,11],[2,8],[4,8],[0,3],[0,6],[3,7],[8,10],[7,11],[2,4],[5,8],[7,9],[3,5],[5,9],[2,7],[1,7]]],[6,7,[[2,9],[2,4],[0,2],[2,7],[4,10],[7,9],[3,10],[8,10],[9,11],[1,3],[4,9],[7,10],[1,8],[3,7],[6,8],[2,5],[1,6],[5,10],[3,5],[7,11],[3,6],[1,4],[5,11],[6,10],[5,9],[1,5],[2,8],[0,4],[6,11],[3,8],[1,7],[6,9],[4,8]]],[7,8,[[1,6],[1,7],[8,10],[0,2],[1,9],[2,6],[1,8],[3,10],[6,10],[2,10],[5,8],[4,6],[7,10],[7,9],[2,5],[1,3],[2,7],[3,7],[6,9],[1,5],[4,11],[0,8],[7,11],[5,10],[4,10],[3,9],[0,5],[4,7],[3,5],[6,8],[1,4],[5,9],[3,6],[4,8],[3,8],[2,4],[2,9],[9,11],[0,3]]],[8,9,[[3,7],[3,11],[1,6],[2,10],[0,4],[3,10],[1,9],[4,9],[3,9],[0,9],[2,8],[1,4],[5,10],[6,11],[4,10],[5,9],[1,10],[6,8],[1,5],[3,5],[1,7],[2,6],[7,9],[5,7],[5,8],[0,2],[2,5],[3,6],[2,9],[1,3],[7,10],[4,6],[3,8],[8,10],[7,11],[2,7],[6,10],[0,8],[5,11],[6,9],[2,4],[4,7],[4,8],[1,8]]]];
const all=[];
for(let a=0;a<12;a++)for(let b=a+2;b<12;b++)if(b-a<=10)all.push([a,b]);
examples.push([9,10,all]);
for(const [q,w,E] of examples){
 if(E.length!==(q===9?54:Math.ceil(11*q/2))||new Set(E.map(x=>x.join())).size!==E.length
  ||E.some(([i,j])=>j-i<2||j-i>w)||Math.max(...E.map(([i,j])=>j-i))!==w)throw Error("bank");
 let minimum=Infinity;
 for(let s=2;s<2048;s+=2)minimum=Math.min(minimum,E.filter(([i,j])=>((s>>i)^(s>>j))&1).length);
 if(minimum!==q)throw Error([q,minimum]);
}
```
