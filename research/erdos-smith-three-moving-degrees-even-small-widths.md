# A third moving degree does not improve the even deletion budget through width 12

The [two-moving-degree theorem](https://github.com/eliottcassidy2000/math/blob/94bd105ebe221d807a5f28d3fc1f61fcfbe6cbb3/research/erdos935-smith-repair-fewest-affected-comparison-degrees.md) gives (D−1)(D−2)/2 erased degree-pairs at even denominator D and k=D sites. The same exact minimum holds with **at most three moving degrees** at D=4,6,8,10,12, for banks attaining the two-degree upper bound. The lower bound needs no positivity-room assumption. Larger even D remain open here. This counts degree-pair labels, not distinct physical pairs.

## Reduction from unbounded integers to finite residues

In each moving degree, choose an extreme fractional perfect matching in its retained graph. Tight pairs force opposite deviations; odd cycles force zero deviations. Let m be the number of nonzero opposite pairs in a degree row, and let n_j count pairs of each nonzero absolute magnitude. The number of pairs with negative sum (all must be erased) is exactly

```
mD − m² − m/2 − (Σ n_j²)/2.
```

This comes from negative-negative pairs, negative-zero pairs, and one negative-positive pair for each two different magnitudes. For every nonzero opposite-residue class, replace the pairs by centered integer representatives. The class D/2 uses both signs. This combines equal-magnitude groups, which cannot increase the count. Opposite pairs of residue zero can all be set to zero: suppose m pairs remain and t nonzero zero-residue pairs are removed. Their old magnitudes are distinct from those of the kept pairs. Their contribution to the excess deletion count was at least t(D−2m)−3t²/2−t/2≥t(t−1)/2, since 2m+2t≤D. Thus no hidden large signed correction gives an advantage over the finite histogram calculation. For this lower bound, the centered rows need not satisfy nonnegativity of the recovered masses.

Each row histogram is symmetric under r↦−r, with both self-opposite classes 0 and D/2 occurring evenly. At each site the three residues must sum to the same unit c mod D, because inversion of J−I forces the load sum to be divisible by D. Multiplying all residues by c⁻¹ changes the target to 1 and only permutes absolute-magnitude classes in the cost formula (fixing the two self-opposite residues), so the cost is unaffected.

## Exact check

Enumerate all such row histograms, and all unordered triples of histograms whose cost would beat the two-degree optimum. Fix the sorted first row. Fill the second row from its histogram; the third residue is then forced. Inside an equal-first-residue block, sort the second row (this only permutes site labels). Zero rows are allowed.

| D | Histograms | Strictly cheaper triples tested | Exact minimum |
|---|---:|---:|---:|
| 4 | 6 | 9 | 3 |
| 6 | 20 | 117 | 10 |
| 8 | 70 | 1722 | 21 |
| 10 | 252 | 30912 | 36 |
| 12 | 924 | 502766 | 55 |

The following replay throws if a strictly better triple has a legal assignment.

```js
function check(D) {
  const H=[], v=Array(D).fill(0), limit=(D-1)*(D-2)/2;
  function gen(r, left) {
    if (r===D/2) {
      if (left%2) return;
      v[r]=left;
      const m=(D-v[0])/2;
      let sq=(left/2)**2;
      for (let j=1;j<r;j++) sq+=v[j]**2;
      H.push({v:[...v], cost:(2*m*D-2*m*m-m-sq)/2}); return;
    }
    for(let a=0;2*a<=left;a++){v[r]=v[D-r]=a;gen(r+1,left-2*a);}
  }
  for(let z=0;z<=D;z+=2){v[0]=z;gen(1,D-z);}
  H.sort((a,b)=>a.cost-b.cost);
  let checked=0;
  for(let a=0;a<H.length;a++)for(let b=a;b<H.length;b++)for(let c=b;c<H.length;c++){
    if(H[a].cost+H[b].cost+H[c].cost>=limit)break;
    checked++;
    const A=[], B=[...H[b].v], C=[...H[c].v];
    for(let i=0;i<D;i++)for(let j=0;j<H[a].v[i];j++)A.push(i);
    function fill(i,lo) {
      if(i===D)return true;
      for(let b=lo;b<D;b++){
        const c=(2*D+1-A[i]-b)%D;
        if(!B[b]||!C[c])continue;
        B[b]--;C[c]--;
        if(fill(i+1,A[i]===A[i+1]?b:0))return true;
        B[b]++;C[c]++;
      }
      return false;
    }
    if(fill(0,0))throw Error("Strictly cheaper three-degree repair at "+D);
  }
  return [D,H.length,checked,limit];
}
for (const D of [4,6,8,10,12]) console.log(check(D));
```

This is an exact bounded optimization in the comparison model. It neither proves the unbounded deletion formula with three degrees nor supplies integer starts for Erdős #935.
