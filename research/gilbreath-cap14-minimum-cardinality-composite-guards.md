# Sparse composite guards for all 66 cap-14 extremal prime patterns

The [guard-prefix census](https://github.com/eliottcassidy2000/math/blob/d70451290102ac103c55dfe74f5d3d86037d4bbe/research/gilbreath-gap-fourteen-253-start-height-1e55.md) asks how far one must sieve in prime order. Dropping that order gives a different exact answer. Among the [66 normalized 253-site extremizers](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md), the optimum **number of odd guard primes** is distributed as follows:
```
what to guard                   minimum count : number of patterns
14 integers beyond either end   7:14, 8:52
interior omissions              19:16, 20:42, 21:8
interior and both ends          19:6, 20:50, 21:10
```
Prime 2 is understood throughout (the candidate primes are odd), so only even offsets need a separate guard. Allowing all primes, rather than only those through 89, does not improve any of these minimum counts. On the 52 patterns needing eight odd primes at the ends there are exactly 12 minimum-cardinality sets per pattern. Of the 14 needing seven, two have four minimum sets and twelve have two. For the combined task every minimum is unique except for two patterns, each with two minimum sets.

## The exact reduction to set cover

For a normalized marked set B, a prime p allows starts a in the complement of {−b mod p : b∈B}. An omitted offset t is forced composite by p for all such starts **iff** this complement consists solely of −t mod p. Equivalently B occupies exactly p−1 residues, and t occupies the one missing residue. If no chosen prime forces t, one can choose a start locally at each chosen prime which keeps both B and t units, and glue those starts by CRT. So separate primes cannot automatically guard t by some hidden joint interaction: every guarded offset must actually belong to the guard class of at least one selected prime. This is a necessary and sufficient set-cover condition.

There are 253 marked offsets, so a forcing prime must satisfy p−1≤253 and is thus at most 251. For each pattern form three universes: even offsets strictly between endpoints not marked, even offsets at distance ≤14 outside either endpoint, and their union. Each eligible prime supplies its missing residue class intersected with the current universe. Results assume the translated values being guarded are above the guard primes. The test is a deterministic compositeness certificate, not a claim that a translated marked pattern exists in primes.

One diameter-1800 example has a combined 19-prime guard:
```
3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,71,73,79.
```
Its only other minimum swaps 79 for 89. In this example eight primes are enough and necessary for the ends alone. The 66-template counts below are exact by branching on an uncovered site; any cover must include one of its candidate primes. This differs from minimizing the largest selected prime or bounding a starting address by CRT when the marked sites are tested for primality.

## Replay (run after obtaining the 66 winners from the linked census)

```javascript
// winners: arrays of normalized integer offsets
const primes=[];for(let p=3;p<=251;p+=2)
 if(!primes.some(q=>p%q===0))primes.push(p);
function cover(w,mode){
 const D=w.at(-1), marks=new Set(w), U=[];
 for(let t=-14;t<=D+14;t+=2)
  if(!marks.has(t)&&(mode==="all"||((t<0||t>D)===(mode==="ends"))))U.push(t);
 const L=U.map(()=>[]);
 for(const p of primes){
  const s=new Set(w.map(x=>x%p));if(s.size!==p-1)continue;
  let r=0;while(s.has(r))r++;
  let m=0n, ids=[];
  for(let i=0;i<U.length;i++)if((U[i]%p+p)%p===r){m|=1n<<BigInt(i);ids.push(i);}
  for(const i of ids)L[i].push([p,m]);
 }
 let best=Infinity,K=new Set;
 function visit(m,seq){
  if(!m){
   if(seq.length<best){best=seq.length;K.clear();}
   if(seq.length===best)K.add(seq.slice().sort((a,b)=>a-b).join());
   return;
  }
  if(seq.length>=best)return;
  let Lmin=null;
  for(let i=0;i<U.length;i++)if(m>>BigInt(i)&1n){
   if(Lmin===null||L[i].length<Lmin.length)Lmin=L[i];
   if(Lmin.length<=1)break;
  }
  for(const [p,b]of Lmin)visit(m&~b,[...seq,p]);
 }
 visit((1n<<BigInt(U.length))-1n,[]);return [best,K.size];
}
for(const mode of ["ends","inside","all"]){
 const C={};for(const w of winners){
  const key=cover(w,mode).join(",");C[key]=(C[key]??0)+1;
 }console.log(mode,C);
}
```

The [weighted cap-10 automatic guard](https://github.com/eliottcassidy2000/math/blob/f4c4a8ecd02b1a698f6c27e952a37674095ef3e6/research/gilbreath-gap-ten-exact-weighted-run-frontier.md) proves existence of a guard from an extremal contradiction. This calculation instead purchases the smallest sufficient bank of named primes, closer to the [noisy CRT sign multicover](https://github.com/eliottcassidy2000/math/blob/da8a7aef8907bddd0151c92ea8406e793e9f6316/research/gilbreath-wheel-sign-recovery-one-lie-and-upgrade-budget.md). The [inverse Jacobsthal upper bound](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md) instead uses the first prime cutoff that forces a large barrier, and does not track the same cost.
