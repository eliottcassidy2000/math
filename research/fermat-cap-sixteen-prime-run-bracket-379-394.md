# Gap cap 16: 379 <= admissible maximum <= 394

18 Dec 2026. Extend the [75-site cap-ten](https://github.com/eliottcassidy2000/math/blob/9039ef50ee8ac4d08151b8f1f779841e4d5137ac/research/gilbreath_cap_ten_maximum_run_seventy_five_20261214.md), [165-site cap-twelve](https://github.com/eliottcassidy2000/math/commit/268a60c8426c45d4c4419481bfc9be60c3fd0403), and [253-site cap-fourteen](https://github.com/eliottcassidy2000/math/commit/07e060470dcbb351308db82dcadd9b66d56e64ba) raw consecutive-prime bounds to the next cap. This is the raw gap, not a positive-depth absolute-difference cap.

**Finite-exact result:** every actual prime run of gaps <=16 has at most 394 sites. In the all-prime admissibility model there is a specific 379-site example spanning 2918 physical units. So 379 <= K <=394 for the maximal admissible run, not for the maximal actual prime run. The exact maximum is not yet determined. Our same-method replay independently recovered all six oriented 75-site and 32 oriented 165-site shapes, spans 450 and 1066, as checks.

## 1. Replay of the upper bound

Use half-offsets, adjacent gaps <=8. Any all-prime admissible shape translates by CRT into one component of the 23-wheel unit list modulo M=111546435. Components split at steps >8. Maximum base length 527. Process subsequent odd primes in increasing order, retaining only components with at least 395 sites. For each component which already misses a residue at the next prime, keep it intact; there is no need to branch into smaller subsets, because any admissible contained shape is still covered. If it saturates the prime p, delete each possible missed residue in separate branches and split again. Normalize by translation and reflection. Every feasible shape is contained in a retained component: this follows by induction, since it must miss some residue at each tested prime, and it cannot cross a gap >8 even after removing sites. Termination with an empty bank is an exhaustive upper certificate.

Prime / retained shapes (up to reflection) / largest component:
```
29 66 511
31 79 490
37 144 480
41 146 469
43 128 457
47 177 449
53 297 445
59 311 416
61 758 411
67 1467 408
71 3774 405
73 5843 401
79 3498 400
83 312 397
89 41 395
97 0 0
```
The bank is empty at 97. For actual primes greater than 97 a covered residue is impossible. Starts <=97 lie in the finite first run 2 through 523 (99 primes), followed by the gap 523->541 of 18. This was verified by an exact sieve. Hence the cap 394 is unconditional for actual primes, including small starting primes.

Replay (JS, integer exact):
```js
const P=[3,5,7,11,13,17,19,23], M=P.reduce((a,b)=>a*b,1);
const h=8, min=395, mask=new Uint8Array(M).fill(1);
for(const p of P)for(let i=0;i<M;i+=p)mask[i]=0;
function add(bank,z){
 if(z.length<min)return;
 let v=z.map(x=>x-z[0]),r=v.map(x=>v.at(-1)-x).reverse();
 let k=v.join(),l=r.join();bank.set(k<l?k:l,k<l?v:r);
}
let B=new Map(),z=[],prev=-9999;
function step(x){if(x-prev>h){add(B,z);z=[]}z.push(x);prev=x}
// 1 -> 29 is a wheel barrier; traverse one period.
for(let i=29;i<M;i++)if(mask[i])step(i);
for(let i=0;i<=29;i++)if(mask[i])step(i+M);
function prime(q){for(let d=3;d*d<=q;d+=2)if(q%d===0)return false;return true}
function max(B){let m=0;for(let s of B.values())m=Math.max(m,s.length);return m}
for(let p=29;p<=97;p+=2){
 if(!prime(p))continue;
 let C=new Map();
 for(const [key,s] of B){
  if(new Set(s.map(x=>x%p)).size<p){C.set(key,s);continue}
  for(let r=0;r<p;r++){
   let v=[],last=-9999;
   for(const x of s){if(x%p===r)continue;if(x-last>h){add(C,v);v=[]}v.push(x);last=x}
   add(C,v)
  }
 }
 B=C;console.log(p,B.size,max(B));
}
if(B.size)throw Error("not excluded");
```

## 2. Explicit 379-site witness

Half-gap word (378 digits, each 1..8):
```
312762435124626151575331321356676543273218153163353154561327236432123465154632337335432124537383153762615334335732732457323423753615157654246383162646651234335451534321636231834531566723373875432634656135612165646573572315162645672732126132186121275157233162165121245364242723735643327245613561846237212483487512151833753154543363627335151266337327365612756433324321351681323646
```
The half-gap histogram for 1..8 is 52, 55, 86, 36, 53, 53, 32, 11. For each odd prime <=379 it misses at least one residue, and no larger prime can be saturated. The 32 primes with exactly one omitted residue are 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 137, 173. Verify by prefix-sum and exact residue sets. This witness was found after 330 normalized nodes in a descending-size DFS choosing the first saturated prime and trying its largest children first; search for the exact maximum is not closed.

The ordinary physical gap absolute-difference apex of this tape is zero. The left edge has control sum 396 and every positive odd incoming value up to 397 cools to 1; 399 is the first failure. Its reflection has sum 414 and first failure 417. The normalized half-gap-minus-one reading has sum 394 and first failure 397 in the listed orientation. All these are finite synthetic wall checks, not a Gilbreath proof. A real prime-tuple realization is conditional on Dickson: prescribe every skipped odd interior location composite with a separate prime greater than 2918, disjoint from the selected positions, then impose the 379 selected prime forms. This is admissible by CRT. No such actual run has been located.

Actual Eratosthenes scan through 10^8: maximum 99 sites at the initial run 2..523, and 74 sites above 97 at 101..523. The specific old hard A/B windows [Heraclitus's comparison](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md), with first appending half-gap >=5 and six append gaps available, occur respectively 9 and 16 times through 10^8; no cross-type pair matches the six append controls even without requiring overlap; none has the other type at index offset 7..11. These are finite scans, not global exclusions. They distinguish the wheel catalogue from the actual prime side.

## 3. Cross-topic archive

- [Distinct summand graph, Zeckendorf and triangular thresholds](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201): a reachability set can be carried without enumerating every construction. Here retain a component if the next wheel already misses a class instead of enumerating every deletion.
- [Farey order-statistics violation ladder](https://github.com/eliottcassidy2000/math/commit/a3540cc1666092182e26ea3c68434fdcc7836332): contiguous intervals separated by genuine barriers supply exact local measure; the discrete wheel component boundaries are a parallel transport, not a Farey prime proof.
- [LRC singular integral vs Euler product](https://github.com/eliottcassidy2000/math/commit/80586792e049a29c70d70ec8de8b754d17eeb37b): exact relations in that model are visible to all prime powers, unlike actual local obstructions here. Finite CRT exclusions are valid; a positive singular series does not itself give a prime tuple.

Next: close 379..394 with maximal-component antichains, and separately compare the named wall controls of eventual extremizers. Do not infer a global first-hit fence from raw gap caps.
