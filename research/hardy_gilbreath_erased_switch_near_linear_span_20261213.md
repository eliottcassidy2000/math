# One-cut erased switch banks with near-linear span at the marked prime 17

**Claim.** For each m≥1 there are m separated binary switches on even integer offsets, of total span O(m log⁶(2m)), such that the whole union is admissible, all 2^m settings have the same first absolute-difference row of normalized gaps, and the local singular-series factor at 17 is larger by exactly 12/11 at the all-ones setting than everywhere else. The rest of the singular series is not held fixed. The construction does not assume or establish prime realization, does not give a fixed maximum gap, and does not change the cap-ten theorem.

The [seminar CRT construction](https://github.com/eliottcassidy2000/math/commit/78cb18e433224be102f71174b466f75b79b1eee0) gives exact control of *all* varying factors via big dilation. Here we keep the well-known five-label reflection box but replace global synchronization by choosing whichever forbidden residue loses the fewest candidate boxes. The packing problem is not a demand that every box occupy the same residues at every prime.

## Packing proof

Work in normalized coordinates and double once at the end. Keep a fixed anchor at 3. Candidate starts are W,2W,…,NW, where W=3·5·7·17=1785. At start a use a+{0,2,3 or 5,6,8}; logical one chooses 3. The gap words are (2,1,3,2) and (2,3,1,2). Their internal absolute first differences are (1,2,1) and both external gaps and comparisons agree. The corners are distinct; their union has 6m+1 points.

At primes 3,5,7 each union box, including the anchor as a residue, has the support of {0,2,3,5,6,8}; it is proper (misses 1,4,4, respectively). Doubling preserves properness at every odd prime and forces a single class at 2. At 17 the occupied normalized residues are {0,2,3,6,8}, plus 5 precisely when some switch is zero. Since every corner has the same cardinality the local factor ratio is (17−5)/(17−6).

For each remaining prime p≤6m+1, discard every start whose full six-label union meets a chosen forbidden class r≠3 (mod p). Among the p−1 available classes a surviving candidate meets at most six, so some r kills at most a 6/(p−1) fraction of the current candidates. All these p are ≥11. After all these deletions at least `N·D_m` remain, where `D_m` is the product of `1−6/(p−1)` over the remaining primes p≤6m+1. At least that many candidates. Pick m when N≥ceil(m/D_m). Primes above 6m+1 cannot be filled by a union of 6m+1 points. Distinct starts already have disjoint boxes. Compare each factor to (1−1/p)^6: their ratio is 1+O(p⁻²), with each ratio positive. Mertens' product gives D_m asymptotic to a positive constant times log⁻⁶(2m), proving the span claim. This argument also supplies a finite bound with **no asymptotic estimates** by taking the finite product literally.

## What cannot be improved by pretending this is just a prime-17 problem

For any fixed maximum raw gap C, globally admissible corners of that density cannot be arbitrarily long, regardless of box geometry: use a finite prime wheel with allowed density ∏(1−1/p)<1/C. Whatever residues the corner misses, every complete wheel period permits the same number of labels by CRT; a possible partial period costs at most one whole period. Hence the upper density is eventually strictly below the ≥1/C density forced by the gap bound. This does not locate the fixed-cap cutoff or prove the exponent six optimal.

The nearest archive transfer is [the endpoint sign sieve](https://github.com/eliottcassidy2000/math/blob/cf4de28b9add8ea7f5d245ecf832cbcdce725c40/05-knowledge/results/chanpak_prime_parity_inverse_20261122/FIXED-GAP-SIEVE.md): retain the product of local losses, but spend it here on selecting affordable addresses rather than predicting parity. The gain is in span while retaining the **marked** wheel; it is not a claim of full singular-series independence. To impose a second wheel, first pin its residue schedule, then rerun the same averaging argument over the unused primes; a finite list of pinned wheels changes the candidate spacing, not the six-label loss per unused prime, provided their prescribed boxes fit in one common progression.

## Replay

Node-compatible replay (replace the last line's print with console.log under Node). Checked 71,166 corners and every required prime for each full union.

```js
const assert=(yes,msg)=>{if(!yes)throw new Error(msg)};
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const U=[0,2,3,5,6,8], W=3*5*7*17;
function pack(m){
  const P=primes(6*m+1).filter(p=>![2,3,5,7,17].includes(p));
  for(let N=m;;N*=2){
    let a=Array.from({length:N},(_,i)=>W*(i+1));
    for(const p of P){
      const b=Array(p).fill(0);
      for(const t of a)for(const u of U)b[(t+u)%p]++;
      let r=0;
      for(let s=0;s<p;s++)if(s!==3%p && (r===3%p || b[s]<b[r]))r=s;
      a=a.filter(t=>U.every(u=>(t+u)%p!==r));
    }
    if(a.length>=m)return a.slice(0,m);
  }
}
function row(x){
  const g=x.slice(1).map((v,i)=>v-x[i]);
  return g.slice(1).map((v,i)=>Math.abs(v-g[i])).join(',');
}
let corners=0;
for(const m of [1,2,3,4,5,6,7,8,10,12,16]){
  const a=pack(m), union=[3,...a.flatMap(t=>U.map(u=>t+u))];
  const occ=(x,p)=>new Set(x.map(t=>2*t%p)).size;
  for(const p of primes(union.length))assert(occ(union,p)<p,'inadmissible union');
  let ref;
  for(let b=0;b<(1<<m);b++){
    const x=[3,...a.flatMap((t,i)=>[0,2,(b>>i)&1?3:5,6,8].map(u=>t+u))];
    const y=row(x);if(b===0)ref=y;
    assert(y===ref,'difference row');
    assert(occ(x,17)===(b===(1<<m)-1?5:6),'local wheel');
    corners++;
  }
}
print(corners);
```
