# A hot Gilbreath collar forces one exact candidate for the next prime

**PROVED for a fixed marked core**, with an **exact consecutive-prime census**. This is a local obstruction to a zero meeting of two exterior ribs, not the prime-2 wall conjecture.

[Growing guarded prime cores](https://github.com/eliottcassidy2000/math/blob/9a77f5fb9c3fe6eb2a79ae482d78298d21e5ea5b/research/gilbreath_multimodulus_cold_regions_with_hot_neighbors_20261215.md) supply arbitrarily long common-congruence interiors with two hot collars. Their construction does not control the two actual exterior primes jointly. The [weighted collar decoder](gilbreath_weighted_ordered_collar_interval_meeting_count_20261215.md) handles separately supplied inventories. The check below uses just one observed exterior prime, the core, and a forced **physical** candidate for the other prime. It also works when the known collar has lost before meeting, as long as its terminal height is above the other collar's sharp threshold.

## Exact uniqueness threshold, and the gap below the winning preimage

Let a_1,...,a_t be any ordered nonnegative drivers, f_i(x)=|x−a_i| on nonnegative integers, T=sum a_i, and T_i=sum_{j>i}a_j. For a prescribed positive final height z, the all-winning preimage is x=z+T. Then:

1. This is the unique preimage iff z>U=max_i(a_i−T_i).
2. Otherwise, let i* be the largest index with a_i>=z+T_i. The largest *other* preimage is exactly T−z−2T_(i*). In particular, no preimage lies strictly between that value and z+T. The empty list has threshold zero.

**Proof.** Trace any alternative backwards, and take the last forward step at which it really loses (input strictly below the driver). Later it can only subtract the remaining drivers; the height just after the loss is therefore z+T_i>0. The lower preimage is a_i−(z+T_i), which exists exactly under the stated inequality and is strictly below a_i. The earlier maps are surjective, since always using an upper inverse branch supplies a preimage. At each earlier step, |x−a|=y implies x≤a+y. Thus the largest possible initial value for this last-loss index is obtained by using only upper inverse branches earlier: it is the lower preimage plus the preceding toll, equal to T−z−2T_i. The tail sums decrease, so the latest admissible loss maximizes the alternative. This is a tail-sensitive threshold, not a cap by the largest core entry. Including z=0 would require removing the duplicate branches at a zero output.

## Arithmetic form

Let the core be consecutive odd primes P_1,...,P_m and let P_- be the immediately preceding prime. Form its interior half-gap triangle. Propagate the actual left half-gap (P_1−P_-)/2 using the successive leftmost entries of that triangle; call the outgoing height z. For the right rib use the rightmost entries as its ordered list in the theorem. If z>U, a zero meeting requires the next prime to be **exactly**
```
P* = P_m + 2(z+T).
```
It is sufficient if it really is the next prime. A composite P* is an arithmetic exclusion, but a prime P* is not sufficient without checking consecutiveness. Even below the uniqueness threshold and for z>0, the theorem excludes every right exterior prime in the open interval between P_m+2(T−z−2T_(i*)) and P*. If the left collar wins throughout, z is its initial half-gap minus its toll T_L. Hence the unique-candidate equality is equivalently
```
P_- + P_+ = P_1 + P_m + 2(T−T_L).
```
This keeps the exterior pair tied by one physical sum, not independent. The guarded-core construction places its ribs above U, but does not tell whether the actual two exterior primes satisfy this sum.

In a maximal same-class mod-six core above 3, an all-winning completion on the right and a winning left rib cannot meet at zero: the two exterior half-gap residues are opposite nonzero residues modulo 3. A completion can nevertheless be forced in an example where the left rib loses, so the stronger threshold is meaningful inside the actual prime array.

## Finite consecutive-prime checks

Sieve all integers through 20,020,000; use odd prime cores with adjoining primes above 3 and at most 20,000,000. For each core build both ordered driver lists by direct absolute differencing. Count only z>U for the right completion. A second set takes 100,000 successive starts (indices 1..100,000 in the zero-based prime list beginning at 5) at each of lengths 6, 9, 16. In the column “new range”, z does not exceed the maximum initial core half-gap, so the global maximum shortcut would not have applied.

| Core set | Panels | Unique completion | New range | P* composite | P* prime but not next | Actual zero |
|---|---:|---:|---:|---:|---:|---:|
| Maximal mod-six runs of length ≥6 | 8,539 | 569 | 489 | 538 | 29 | 2 |
| Three specified lengths | 300,000 | 19,703 | 17,264 | 16,699 | 2,882 | 122 |

For every qualified panel the actual equality of the ribs agreed with P* being the immediate next prime. Example: the core 223,227,229,233,239,241 with preceding 211 has z=2, U=1, T=6; P*=257 is prime, but 251 comes next and the actual meeting is nonzero. In the maximal run from 8,699,077 to 8,699,179 with preceding 8,699,069, the known height is 5, above U=3 and below the core maximum 18. The prescribed 8,699,219 is the next prime, so the local meeting really is zero. These are checks on unedited prime panels, not a probability estimate for large cores.

The [older marked interval flux register](https://github.com/eliottcassidy2000/math/blob/75cde8fb2a9c1b1b8d533ee638e2c3e0b7396caa/research/sparse_interval_flux_mod_four_readout.md) and the [fixed-layout versus named test distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) both point to retaining the last actual change point. Here its tail toll gives an exact arithmetic exclusion window. The next missing prime input is a bound on how often the reflected candidate is the actual consecutive prime for the growing guarded panels. Even such a local bound would still need a transfer back to the wall.

## Replay

Run this with Node. The generic and maximal-run controls are independent scans of the same sieve.

```js
const cap=2e7,S=new Uint8Array(cap+20001),P=[];
for(let i=2;i<S.length;i++)if(!S[i]){
  if(i>3&&i<=cap)P.push(i);
  for(let j=i*i;j<S.length;j+=i)S[j]=1;
}
const box=()=>({cases:0,qual:0,novel:0,composite:0,primeNotNext:0,zero:0});
const maximal=box(),generic=box();
function run(i,j,H){
  H.cases++;
  let x=(P[i]-P[i-1])/2,y=(P[j]-P[j-1])/2;
  let v=P.slice(i+1,j).map((z,k)=>(z-P[i+k])/2);
  const M=Math.max(...v),A=[];
  while(v.length){
    x=Math.abs(x-v[0]); y=Math.abs(y-v.at(-1)); A.push(v.at(-1));
    v=v.slice(1).map((z,k)=>Math.abs(z-v[k]));
  }
  let U=0,T=0;
  for(let k=A.length-1;k>=0;k--){ U=Math.max(U,A[k]-T); T+=A[k]; }
  if(x<=U)return;
  H.qual++; if(x<=M)H.novel++;
  const candidate=P[j-1]+2*(x+T);
  if(candidate>=S.length || ((candidate===P[j])!==(x===y)))throw Error("completion");
  H[S[candidate]?"composite":candidate===P[j]?"zero":"primeNotNext"]++;
}
for(let i=0;i<P.length;){
  let j=i+1; while(j<P.length&&P[j]%6===P[i]%6)j++;
  if(i>0&&j<P.length&&j-i>=6)run(i,j,maximal);
  i=j;
}
for(let i=1;i<=100000;i++)for(const n of [6,9,16])run(i,i+n,generic);
console.log(maximal,generic);
```
