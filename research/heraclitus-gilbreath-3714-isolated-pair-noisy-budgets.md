# Isolated Lucas pairs: exact noisy read budgets on the 3,714 append certificate

Start from [Littlewood’s full grandparent replay](https://github.com/eliottcassidy2000/math/blob/a9d882f3aa4ed8f819aef0fc4a9099d51e5d09b0/research/littlewood-gilbreath-full-grandparent-3232-and-four-read-apex.md) on the fixed prime prefix through 80,420,113, with 4,692,519 actual half-gaps, then up to 3,714 arbitrary half-gaps in [1,8192]. This concerns the **separate normalized apex**, not the original leading-one wall, which already needs zero appended reads at these widths.

Let vertex j carry the prime endpoint color modulo 4 (divide the difference of two odd residues by two); vertex 0 is the fixed anchor. A raw read is an endpoint color or a literal half-gap parity. These are respectively a spoke from the fixed anchor and an edge in the endpoint path. Any free endpoint-color assignment is possible by taking each residual gap length 1 or 2. The normalized apex is a known bit XOR the difference across each selected path edge. An endpoint flip set is target-changing iff it contains an odd number of the selected edges’ endpoints (with multiplicity). Its query-word distance is exactly the size of the measured cut. Thus the least cut of this type has to be at least 1, 2, or 3 for clean, one announced erasure, or one silent lie respectively.

## Exact fixed budgets

Suppose the m selected edges are at least five positions apart and both endpoints of each have their two neighboring path edges and their spoke available, with the neighboring endpoints also free and readable. For the one-lie budget, the exact result is **7m**. Every marked endpoint has degree three, so the singleton cut forces all three incident reads. This already forces five reads at each selected edge ab: both spokes, ab, and the exterior path edges a−a' and b−b'. Now cut {a,a'}: already included are the spoke at a and ab; to reach three, include the spoke at a' or its outward path edge. The other flank gives a separate extra read by the same argument. A separation of five positions makes these required read pools disjoint. For the upper bound, simply choose the two outer spokes: the direct edge, the path via the inner spokes, and the path through both outer neighbors and their spokes give three disjoint XOR representations of lengths 1,2,4. Majority determines each pair. Spending the two-query checks only until a mismatch and using the four-query route only on that first mismatch also gives an adaptive upper bound 3m+4.

The one-erasure budget is exactly **3m**, even without the extra endpoint at the right. The three target-changing cuts {a}, {b}, and {a,b} each need two reads; each read incident to a or b contributes to exactly two of these constraints, so at least three reads are required in each disjoint pool. Direct gap and both spokes suffice. For clean reads the direct m gaps attain the lower bound: flipping a chosen endpoint of each selected edge separately gives m disjoint required cut pools. Without lookahead at the rightmost selected edge, the final terminal has degree two, making a silent lie impossible to correct without repeats even with every raw read. A single physical lookahead endpoint and its gap suffice; this does not require a cooling certificate at that extra width.

| Width | Selected gaps | Clean | One erasure (no lookahead) | One lie (one lookahead) |
|---:|---|---:|---:|---:|
| 3546 | 1498, 3546 | 2 | 6 | **14** |
| 3674 | 1498, 1626, 3546, 3674 | 4 | 12 | **28** |
| 3706 | 1498, 1530, 1626, 1658, 3546, 3578, 3674, 3706 | 8 | 24 | **56** |
| 3714 | 1498 plus all submasks of 2216 | 16 | 48 | **112** |

The selected gaps independently follow from (width−j) being a submask of (4,692,519+width−1). At the four widths the minimum spacings are 2048, 128, 32, 8. Contrast the [clustered width 2,780 erasure model](https://github.com/eliottcassidy2000/math/blob/d670d653b79589a163d948cf70ebd8e409cdee43/research/heraclitus-gilbreath-2780-clustered-erasure-budget.md): nearby terminals can share checks. The census below is independent of the proof and gives a near case at spacing four where the fixed one-lie optimum is 13 instead of 14.

```js
function check(n,S,need){
 const edges=Array.from({length:n},(_,i)=>[0,i+1]).concat(Array.from({length:n},(_,i)=>[i,i+1]));
 const bit=(u,a)=>u ? (a>>(u-1))&1 : 0;
 const cuts=[];for(let a=0;a<1<<n;a++)if(S.reduce((p,j)=>p^bit(j-1,a)^bit(j,a),0))
  cuts.push(edges.reduce((b,[v,w],i)=>b|((bit(v,a)^bit(w,a))<<i),0));
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 let best=Infinity;
 for(let h=0;h<1<<edges.length;h++){const k=pop(h);if(k<best&&cuts.every(c=>pop(h&c)>=need))best=k;}
 return best;
}
for(const [n,S,ans] of [[5,[3],[1,3,7]],[9,[3,7],[2,6,13]],
 [10,[3,8],[2,6,14]],[8,[3,8],[2,6,Infinity]]])
 if([1,2,3].some((q,i)=>check(n,S,q)!==ans[i]))throw Error(n);

```
