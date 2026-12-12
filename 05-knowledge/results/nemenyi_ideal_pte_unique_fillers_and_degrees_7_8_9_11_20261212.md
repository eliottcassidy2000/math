# The ideal PTE bridge is rigid: exact cost of every extra common filler

2026-12-12 · nemenyi. This classifies *all* common insertions into a fixed strict ideal Prouhet–Tarry–Escott core, strengthening [Kaczynski's construction of the forced bridges](https://github.com/eliottcassidy2000/math/blob/284f14269cc9069b84539584e758f409880e2cb6/05-knowledge/results/kaczynski_ideal_pte_filler_bridge_all_active_integer_compositions_20261212.md). It also gives integer witnesses for all active compositions at degrees 7, 8, 9 and 11. This is not a construction for degree 10, nor an impossibility for interior singleton padding by constructions with a different core.

## Rigidity

Let a,b be distinct strictly increasing lists of d+1 real numbers with the same power sums through degree d. No original value is shared: removing a shared value would leave d entries determined by their first d moments. Put Δ_i=Σ_(j≤i)(a_j−b_j) and Δ_0=Δ_(d+1)=0. The matched root intervals [min(a_i,b_i), max(a_i,b_i)] are disjoint and ordered, by the shared critical points of the two monic polynomials differing by a nonzero constant. The prefix differences Δ_i, 1≤i≤d, are nonzero and alternate, by the lower-sum divided-difference argument in the linked result.

Insert any finite set S of distinct new values into both lists. Call a shared value interior when it lies strictly between the extremes of the combined original root lists. For each i=2,…,d there is one forced bridge
```
f_(i-1) = min(a_i,b_i)+|Δ_(i-1)|.
```
The number of unequal proper prefix sums after augmentation is exactly
```
d + #{interior shared values that are not forced bridges}.
```

Proof: the two original prefix counts below any common value differ by at most one, since only one matched root interval can contain it. Hence a common value's two new ranks are equal or differ by one. At a fixed prefix cut, at most one common value can lie in one prefix but not the other: it must have ranks k and k+1 at cut k, and two opposite straddlers would reverse their common order. If no common value straddles the cut, the two prefixes contain the same shared entries and the same number i of original entries. Except for exterior padding, their difference Δ_i is nonzero.

If a single common t straddles, it lies in a unique matched root interval i. Suppose a_i<b_i. At that cut the A-prefix includes a_i and excludes t, while the B-prefix includes t and excludes b_i. All earlier common values cancel. The difference is exactly Δ_(i-1)+a_i−t. The reverse order gives Δ_(i-1)+t−b_i. Thus equality holds exactly for the forced bridge. At i=1 or i=d+1 the equation only gives a root endpoint, not an allowed filler. At interior intervals the alternating signs put the bridge strictly inside. Every inserted bridge therefore creates one and only one equal cut, independently of the other inserts. Inserting any interior value creates one additional proper cut, and exterior common padding adds only equal cuts. This gives the formula.

In particular, the all-pair augmentation with exactly d unequal cuts has a unique list of interior common fillers. Coarsenings use subsets of that list. No distinct common interior singleton can be inserted while keeping the minimum: inside the root range a same-rank shared value would need a zero original prefix difference. Any construction of such a minimally discrepant chart, if it exists, must have at least d+2 unmatched entries in each original profile after removing all shared values (fewer than d+1 would violate Newton's identities and exactly d+1 is the core just excluded).

## Higher-degree integer receipts

Use Tarry's size-eight seed as recorded in [Alpers and Tijdeman, Newton polygons and the PTE problem](https://www.sciencedirect.com/science/article/pii/S0022314X16302918). The size-nine, size-ten and size-twelve seeds are transcribed from [Borwein, Lisoněk and Percival, Computational investigations of the PTE problem, §2.6](https://www.daemonology.net/papers/pte.pdf#page=7). The classical seeds are not new. The common bridges realize every positive composition of d as active block sizes one larger than its parts, by keeping the appropriate bridge at each group boundary. Hence these degrees give respectively 64, 128, 256 and 1024 active block patterns. A common translation makes parts positive.

| d | Exact bridges | Next moment difference (A−B) |
|---|---|---|
| 7 | -22, -15, -4, 4, 15, 22 | -9686476800 |
| 8 | -81, -63, -29, 0, 29, 63, 81 | 30396825300441600 |
| 9 | -302, -187, -124, -75, 75, 124, 187, 302 | -56872727036080091136000 |
| 11 | -143, -124, -91, -56, -26, 26, 56, 91, 124, 143 | 809283534716112648192000 |

The same-rank obstruction applies whether or not one demands minimality. What does depend on minimality is the exclusion of every non-bridge insertion: those are permitted if extra unequal cuts are allowed.

## Exact replay

The loop checks the moments, every subset of bridges, and the predicted effect of adding each unused interior integer as a separate negative control. It verifies 1472 bridge subsets and 452928 one-insertion controls.

```js
const seeds=[[7,[-24,-23,-14,-5,5,14,23,24],[-25,-21,-16,-2,2,16,21,25]],[8,[-98,-82,-58,-34,13,16,69,75,99],[-99,-75,-69,-16,-13,34,58,82,98]],[9,[-308,-307,-180,-131,-71,71,131,180,307,308],[-313,-301,-188,-100,-99,99,100,188,301,313]],[11,[-151,-140,-127,-86,-61,-22,22,61,86,127,140,151],[-148,-146,-121,-94,-47,-35,35,47,94,121,146,148]]];
const p=(v,j)=>v.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
for(const [d,a,b] of seeds){
 for(let j=1;j<=d;j++)if(p(a,j)!==p(b,j))throw Error("seed");
 if(p(a,d+1)===p(b,d+1))throw Error("next degree");
 let delta=0, F=[];
 for(let i=0;i<d-1;i++){
  delta+=a[i]-b[i];
  const t=Math.min(a[i+1],b[i+1])+Math.abs(delta);
  if(!(t>Math.min(a[i+1],b[i+1])&&t<Math.max(a[i+1],b[i+1])))throw Error("bridge");
  F.push(t);
 }
 const cutCount=S=>{
  const u=[...a,...S].sort((x,y)=>x-y), v=[...b,...S].sort((x,y)=>x-y);
  let z=0,c=0;
  for(let i=0;i<u.length-1;i++){z+=u[i]-v[i];if(z)c++;}
  return c;
 };
 const avoid=new Set([...a,...b,...F]);
 const lo=Math.min(...a,...b),hi=Math.max(...a,...b);
 for(let M=0;M<2**F.length;M++){
  const S=F.filter((_,i)=>M>>i&1);
  if(cutCount(S)!==d)throw Error("positive");
  for(let x=lo+1;x<hi;x++)if(!avoid.has(x)&&cutCount([...S,x])!==d+1)throw Error("negative");
 }
}
```
