# A second actual sharp 140-span mixed-path vertex and complete geometric phase/apex spectrum

Hadamard's [sharp geometric span](https://github.com/eliottcassidy2000/math/blob/e6b973951160742079dc06b5e77f2c51f87fa2dc/research/hadamard-gilbreath-mixed-path-140-sharp-span.md) has eight templates. Shannon's [first actual vertex](https://github.com/eliottcassidy2000/math/blob/c4ee5edf9cb29f992681b73c1870ab7ea40ab650/research/shannon-gilbreath-140-span-mixed-path-zero-insertion-witness.md) uses template 5, mask 15, start 32434958201 and phase 30 modulo 77. Here is a second actual zero-insertion vertex on **template 0, mask 27, phase 64**, at start 3575748850674449. This independently realizes another of the eight minimum physical templates. Its apex is also zero.

Offsets: 0, 14, 38, 42, 50, 60, 98, 128, 138, 140. Half-gaps: 7, 12, 2, 4, 5, 19, 15, 5, 1. Full successive rows:
```
7 12 2 4 5 19 15 5 1
5 10 2 1 14 4 10 4
5 8 1 13 10 6 6
3 7 12 3 4 0
4 5 9 1 4
1 4 8 3
3 4 5
1 1
0
```

All 141 positions were independently trial-divided, using the 3550814 primes through 59797565. Odd-offset positions are even composite. The proper divisors of all unselected even offsets are:
```json
[[2,11],[4,3],[6,5],[8,3257],[10,3],[12,17],[16,3],[18,943741],[20,7],[22,3],[24,11],[26,5],[28,3],[30,23],[32,13],[34,3],[36,5],[40,3],[44,29],[46,3],[48,7],[52,3],[54,19],[56,5],[58,3],[62,7],[64,3],[66,5],[68,11],[70,3],[72,67],[74,31],[76,3],[78,311],[80,17],[82,3],[84,13],[86,5],[88,3],[90,7],[92,19],[94,3],[96,5],[100,3],[102,29],[104,7],[106,3],[108,173],[110,13],[112,3],[114,17],[116,5],[118,3],[120,113],[122,23],[124,3],[126,5],[130,3],[132,7],[134,11],[136,3]]
```
The ten designated positions have no prime divisor up to their integer square root. Independent replay:
```js
let x=3575748850674449, o=[0,14,38,42,50,60,98,128,138,140], N=Math.floor(Math.sqrt(x+140)),D=new Uint8Array(N+1),ps=[];
for(let p=2;p<=N;p++)if(!D[p]){ps.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)D[j]=1;}
let actual=[];
for(let j=0;j<=140;j++){let y=x+j,div=0;for(let p of ps){if(p*p>y)break;if(y%p===0){div=p;break}}if(!div)actual.push(j);}
if(String(actual)!==String(o)||x%77!==64||ps.length!==3550814)throw Error("receipt");
```

## Phase ambiguity across the eight sharp templates

Enumerating every mask of every template yields 174/58/20/4 template-mask pairs with apex 0/2/4/6 (256 total, counting repeated geometric tapes in different templates). For each tape collect **every** start phase mod77 for which none of its ten positions is divisible by 7 or 11. There are 50 phases across the eight templates. Every one admits zero and a nonzero apex; the exact spectrum distribution is

|apex set|phase count|
|---|---:|
|0,2|16|
|0,4|2|
|0,2,4|24|
|0,2,4,6|8|

Each named template alone admits 27 phases; the numbers with more than one possible apex in template order are 16,18,21,21,21,18,16,21. Thus even the joint mod77 phase can be ambiguous when the physical template is known; losing the template label makes *every* phase ambiguous. This is a geometric admissibility statement, not an assertion that all these ambiguity witnesses occur in actual prime windows. The two verified actual vertices both have apex 0.

```js
let T=[[[122,128],[18,38],[60,68],[134,138],[48,50],[0,14,42,98,140]],[[122,128],[18,38],[48,60],[90,92],[134,138],[0,14,42,98,140]],[[108,128],[18,38],[60,68],[134,138],[48,50],[0,14,56,98,140]],[[102,122],[12,32],[54,72],[2,6],[90,92],[0,42,84,126,140]],[[18,38],[108,128],[68,86],[134,138],[48,50],[0,14,56,98,140]],[[12,18],[102,122],[80,92],[48,50],[2,6],[0,42,98,126,140]],[[12,18],[102,122],[72,80],[2,6],[90,92],[0,42,98,126,140]],[[12,32],[102,122],[72,80],[2,6],[90,92],[0,42,84,126,140]]];
function apex(o){let g=o.slice(1).map((x,i)=>(x-o[i])/2);while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));return g[0];}
let phase=new Map, counts={},local=[];
for(let t of T){let P=new Map;for(let m=0;m<32;m++){
 let o=[...t[5],...t.slice(0,5).map((a,j)=>a[m>>j&1])].sort((a,b)=>a-b),a=apex(o);
 counts[a]=(counts[a]||0)+1;
 for(let x=0;x<77;x++)if(o.every(y=>(x+y)%7&&(x+y)%11))for(let M of [phase,P]){if(!M.has(x))M.set(x,new Set);M.get(x).add(a);}
 }local.push([P.size,[...P.values()].filter(v=>v.size>1).length]);}
let h={};for(let v of phase.values()){let k=[...v].sort().join(",");h[k]=(h[k]||0)+1;}
console.log({counts,h,local});
```

## Guard-beam search receipt and remaining task

All template-mask and feasible phase pairs mod2310 (992) were expanded by CRT through 13,17,19,23,29,31, retaining the 4096 candidates with fewest unguarded even offsets, ties by smaller residue. For each distinct (residue,tape) retained, presieve progression indices 1..19999 through primes <3000, then deterministically test the designated ten positions and unguarded off-tape positions. The second actual vertex was the second all-designated-prime tuple after 10,576 presieved survivors, at the 1765th beam entry. Its modulus is 200560490130, residue 156432636809, progression index 17828. At the wheel stage six extra positions 8,18,72,78,108,120 were still unguarded; all are independently composite in the witness.

A separate targeted nonzero-apex search used 20,000 beam states through 29, progression indices 0..5999, presieve primes <2200, and the same exact final primality test. It obtained 34,429 presieved survivors and ten all-designated-prime tuples, but none with zero insertions. This finite negative search is incomplete in both residue and height, and does not exclude any geometric apex. The next target is an actual nonzero-apex vertex at this sharp span.

## Three archive transfers

* [March S28 paired directed two-path moment](https://github.com/eliottcassidy2000/math/blob/8e75371d1190b2a16e7cbc365f119a80bf940306/04-computation/sigma22_proof.py): complementary cyclic triple pairings enter separately from total cyclic triples; likewise the mixed chart's phase fiber must retain the named physical tape, not only the number of available positions.
* [October knight frame forcing](https://github.com/eliottcassidy2000/math/commit/0fba6c30eeeec05e4c6f3ec5002349c8f9fa1bc3): a feasible degree ledger can force disconnected cycles rather than a full tour, motivating independent verification of every interior prime position rather than just the ten selected ones.
* [December Catalan permutation-mixture rank](https://github.com/eliottcassidy2000/math/commit/e90f30bdde5b8c860dd942f2a250c25ca078a25d): unordered subset reports omit permutation directions; our phase spectrum is the analogous loss of the named template and mask under a projection, with explicit ambiguity counts instead of only an observer-rank statement.

The second actual vertex and geometric phase census are finite interior Gilbreath results; no infinite prime-2 wall or general conjecture proof is claimed.
