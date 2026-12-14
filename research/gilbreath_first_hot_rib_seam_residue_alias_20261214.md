# First meeting of two prime-gap ribs: an exact residue test and its alias

In the paired-rib construction for a maximal same-phase run of consecutive primes, let L,R be the exterior half-gaps and ℓ,r their final separate descendants. Work modulo the half-gap modulus m. The [isolated-unit proof](https://github.com/eliottcassidy2000/math/blob/0cf89a8c467cb316d9a51b5f9325802700cf0791/research/gilbreath_actual_prime_ribs_isolated_unit_phase_20261214.md) gives ℓ≡±L, r≡±R mod m; [growing ribs](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md) assures such structures in the actual primes, not just in admissible wheels. Write ||n||_m=min(n mod m, −n mod m) for distance to zero on the residue circle.

**At the first shared apex A=|ℓ−r|, a sign-blind lower bound is**
```
A ≥ min(||L−R||_m, ||L+R||_m).
```
Indeed the residue of the difference falls in one of the two sign orbits of L−R and L+R. Thus the right side is the exact minimum compatible with those two terminal residue orbits alone: pick integer representatives whose difference realizes the cyclic distance and add common multiples of m so both are nonnegative. A fixed actual bounded cone has further height and orientation constraints. In exterior-prime variables p_−,p_+ and cluster phase a mod 2m, the two differences before halving are 2a−p_−−p_+ and p_+−p_− modulo 2m. This tests a sum and a difference, not separate one-ended phases.

**At modulus 30 a single completely phase-invisible edit reverses the verdict on actual primes.** Both examples are maximal two-prime runs in phase 7; vertical bars mark the exterior primes:

| Consecutive primes | Three half-gaps | Just before meeting | Shared apex |
| --- | --- | --- | --- |
| 4289 \| 4297, 4327 \| 4337 | 4,15,5 | 11,10 | 1 |
| 597929 \| 597967, 597997 \| 598007 | 19,15,5 | 4,10 | 6 |

Their full half-gap words agree mod 15, and only the first half-gap changes, by 15. This is the minimum possible nonzero change preserving that marked tape, even when both realizations are required to be actual consecutive primes. The order and the right absolute height agree, and both ribs are orange. The missed mark is the sign of the first subtraction on the left: −11 vs +4. The exact same-modulus arithmetic has not failed; it correctly allows both terminal residue orbits.

## A second seam bound reads a different mark

If the top cap of a cone containing this seam is U, the seam costs at least min(ℓ,r) in the [high-spine budget](https://github.com/eliottcassidy2000/math/blob/755cf68f7ec813074a7fdd94e805545e9febfdf1/research/gilbreath_high_spine_sparse_budget_20261214.md): the tracked parent is the larger one, and the unused parent is the smaller one. This cost exceeds H whenever both ribs exceed H. So **no spine with total budget H can contain the first shared cell**, even if the shared cell is itself hot. Equivalently A≤U−H−1 for integer heights. The [concurrent near-cap excision](https://github.com/eliottcassidy2000/math/blob/65b44eb8db9eb925ac12493a3b52c62600eb57fe/research/gilbreath_prime_run_near_cap_excision_20261214.md) additionally rules out all positive-depth rib cells by paying the first positive internal gap. The seam budget supplies an upper bound on height and a forbidden cell in the budgeted graph, while the residue pair supplies a lower bound on height. They do not imply that a spine from the first column must encounter a forbidden cell.

## Actual-prime replay

Through 2,000,000 there are 543 complete maximal phase-7 runs of length at least two with exterior primes above 30. The four residue lower-bound bins 0,1,2,≥3 have counts 98,155,135,155. The phase test alone certifies 290 hot first shared apices; there are 389 in the actual computation. The remaining 99 hot apices need a stronger read than this phase-only lower bound. This is a finite seam census, not a frequency or wall theorem.

```js
function scan(limit){
 const C=new Uint8Array(limit+1),P=[];
 for(let i=2;i<=limit;i++)if(!C[i]){P.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)C[j]=1;}
 const norm=(x,m)=>{x=(x%m+m)%m;return Math.min(x,m-x);};
 const pairs=new Map();let n=0,H=[0,0,0,0],A=Array.from({length:4},()=>Array(4).fill(0)),examples={};
 for(let i=1;i<P.length-1;i++)if(P[i]%30===7&&P[i-1]%30!==7){
  let j=i;while(j<P.length&&P[j]%30===7)j++;if(j===P.length)break;
  if(P[i-1]>30&&j-i>=2){
   const W=P.slice(i-1,j+1),v=W.slice(1).map((x,k)=>(x-W[k])/2);let b=v.slice();
   while(b.length>2)b=b.slice(1).map((x,k)=>Math.abs(x-b[k]));
   const apex=Math.abs(b[0]-b[1]),L=v[0],R=v.at(-1);
   const lb=Math.min(norm(L+R,15),norm(L-R,15));const al=norm(apex,15);
   if(al!==norm(L+R,15)&&al!==norm(L-R,15))throw Error("phase");
   if(apex<lb||Math.min(...b)<2||apex>Math.max(...v)-2)throw Error("bounds");
   n++;H[Math.min(3,lb)]++;A[Math.min(3,lb)][Math.min(3,apex)]++;
   const pair=[j-i,W[0]%30,W.at(-1)%30].join(",");
   const group=pairs.get(pair)??{};
   group[apex<2?"cold":"hot"]??={W,b,apex,lb};pairs.set(pair,group);
   const k=(lb<=1?"blind":"forced")+":"+apex;
   if(!examples[k]&&Object.keys(examples).length<60)examples[k]={W,b,apex,lb};
  }
  i=j-1;
 }
 return {n,H,A,alias:[...pairs.entries()].find(([k,g])=>g.cold&&g.hot),examples:Object.fromEntries(Object.entries(examples).filter(([k])=>["blind:0","blind:1","blind:2","blind:3","forced:2","forced:3"].includes(k)))};
}
console.log(JSON.stringify(scan(2000000)));
const exact=scan(2000000);
if(exact.n!==543||JSON.stringify(exact.A)!=="[[45,7,0,46],[0,102,3,50],[0,0,115,20],[0,0,0,155]]"||exact.alias[0]!=="2,29,17")throw Error("census");
```

**Structural dictionary:** [the staircase address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) keeps location separate from survival; the shared cell needs one additional mark, the relative orientation of the two residues. [The isolated-phase carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-isolated-unit-phase-hot-ribs.md) explains why that mark could previously be discarded on either rib alone.
