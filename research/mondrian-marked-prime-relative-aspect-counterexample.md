# Prescribing a prime valuation can temporarily defeat the smallest Mondrian gap

Compare the [unmarked aspect frontier](https://github.com/eliottcassidy2000/math/commit/92504db79c8f34a3d2c1ec6d0735fb5fc1de6a95) and the [CRT construction of minimum gaps with prescribed valuations](https://github.com/eliottcassidy2000/each-problem/blob/d6a61651a1d2e08641629a907259c24692fb2fdf/mondrian/exact-side-gap-with-prescribed-axis-valuations.md). The latter answers existence of a minimum gap, not always its optimality under a bounded area budget.

In this pattern let a,b be integer axis multipliers of the primitive 16128 × 6600 rectangle. Put A=672, B=275, K=AB=184800, P=ab, d=|Aa−Bb|>0, and m=min(Aa,Bb). The actual gap is 24d, the excess aspect ratio is d/m, and KP=m(m+d).

## General eventual transfer

Impose any finite family of exact valuation conditions. Let d₀ be the least allowed positive gap in the reduced units (so the actual gap is 24d₀). The CRT construction gives an arithmetic progression of legal positive witnesses to d=d₀: the scale pair increases by (Bq,Aq) each step, for some integer q>0. Delete a finite prefix to avoid all shape walls along this progression. The short side increases by the constant s=Kq. If the current short side is m and the budget N is less than the cost of the next witness, then any candidate short side is strictly below

    sqrt(KN) < sqrt((m+s)(m+s+d₀)) < m+s+d₀.

Any competitor with d≥d₀+1 would need a short side at least (1+1/d₀)m to tie. Therefore **every budget after a progression witness with m≥d₀(s+d₀) is won by a minimum-gap member** (possibly a better member outside that particular progression). This gives excess aspect ratio d₀/sqrt(KN)+O(1/N). It does not rule out nonminimum gaps at earlier budgets.

## Exact counterexample and recovery at p=29

Require v₂₉(a)=1, v₂₉(b)=0. Since p=29 divides neither A nor B, d=1 is attainable. Every ratio a/b has nonzero 29-adic valuation and is therefore off the [tile-shape walls](https://github.com/eliottcassidy2000/math/blob/cbb4972b8d96651d038db1ad825acc956caa6284/research/mondrian-24-affine-collision-spectrum.md): those ratios are the primitive tile area divided by two tile widths, all prime to 29 in the [coordinate CSV](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv). Also Aa≠Bb here.

| Inclusive area-multiplier budget | A minimizing scale pair | d | Short side m |
|---:|---:|---:|---:|
| 5,556,980–60,093,161 | (1508,3685) | 1 | 1,013,375 |
| 60,093,162–102,198,000 | (4959,12118) | **2** | 3,332,448 |
| 102,198,001 | (6467,15803) | 1 | 4,345,824 |

In particular there is a whole interval where **gap 48 beats every gap-24 board**, despite gap 24 having been affordable since the first row. This is a relative-aspect effect, not a change in gap attainability.

**Finite replay.** The least gap-one points lie on (133,325)+(275,672)k and (142,347)+(275,672)k. The least passing k's are 5 and 23, respectively. Until the second point is affordable, m≤sqrt(KN), so any competitor beating the first gap-one board must have d≤4. Enumerating the narrow band |Aa−Bb|≤4, restricted to the marked valuations, gives the displayed records. Exact comparisons use cross-products d₁m₂ and d₂m₁.

**No later exception.** After the second gap-one point, the next short-side marks are 6,372,575, 9,705,024 and 11,731,775. Each successor m' satisfies m'+1≤2m. A competitor with d≥2 would need m_comp≥2m but would have m_comp<sqrt(m'(m'+1))<m'+1. Afterwards, consecutive gap-one marks differ by at most 2pK: on either sign, k must lie in one residue class mod p, and only one of its p lifts mod p² is forbidden by v_p(a)=1; b is automatically a unit. Thus a next mark is available within two steps of size pK, and m≥11,731,775>2pK+1. The same comparison proves that from budget **102,198,001** onward the latest affordable gap-one board always wins.

```js
const A=672,B=275,K=A*B,p=29;
const ok=x=>{if(!x)throw Error("frontier mismatch");};
const legal=(a,b)=>a%p===0 && a%(p*p)!==0 && b%p!==0;
const first=5556980,end=102198001,lo=1013375,hi=4345824;
ok(16*lo*lo < K*(end-1) && 25*lo*lo> K*(end-1));
ok((hi+1)**2>K*(end-1));
const cand=[];
for(let a=p; A*a<=hi+5; a+=p)
  for(let b=Math.ceil((A*a-4)/B);b<=Math.floor((A*a+4)/B);b++){
    if(b<=0||!legal(a,b))continue;
    const P=a*b,d=Math.abs(A*a-B*b),m=Math.min(A*a,B*b);
    if(first<=P && P<=end && d*lo<=m) cand.push([P,d,m,a,b]);
  }
cand.sort((x,y)=>x[0]-y[0]);
const best=[];
for(const x of cand){
  const last=best.at(-1);
  if(!last || x[1]*last[2]<last[1]*x[2])best.push(x);
}
ok(JSON.stringify(best)===JSON.stringify([
  [first,1,lo,1508,3685],[60093162,2,3332448,4959,12118],
  [end,1,hi,6467,15803]
]));
const gap1=[];
for(let k=0;k<=63;k++)for(const [a0,b0] of [[133,325],[142,347]]){
  let a=a0+B*k,b=b0+A*k;
  if(legal(a,b))gap1.push(Math.min(A*a,B*b));
}
gap1.sort((x,y)=>x-y);
ok(gap1.join()==="1013375,4345824,6372575,9705024,11731775");
ok(gap1.at(-1)>2*p*K+1);
for(let i=2;i<gap1.length;i++)ok(gap1[i]+1<=2*gap1[i-1]);
```
