# Disjoint orange staircases: the exact obstruction and the source colors it suggests

Use the [picture coordinates and original overlapping cover](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md). The top starts with the gap 3→5 at x=0, A is the half-gap difference array, and orange means A≥2. The top input interval of (x,t) is [x,x+t+1). The full triangle on [a,b) includes exactly the cells whose input intervals it contains. We treat sharing a cell as overlap and impose strict separation from the outer line as x>s·t with x>0 (in cell coordinates). The obstruction below holds even if touching the outer line is allowed.

## Exact theorem for finite and infinite covers

Join two orange intervals if they share a top input cell. For each connected component take the hull of its intervals, [a,b). A cover by finite, cell-disjoint, top-attached full triangles strictly inside the wedge exists **iff** every component has a finite hull with a>0 and a>s(b−a−1).

A required interval cannot be split across pieces: its orange cell belongs to one piece and that piece must contain all its top inputs. Distinct pieces have disjoint top bases, because the base consists of their depth-zero cells. Thus intersecting requirements must be in the same piece, and by transitivity every component forces its entire hull into one piece. Different components have disjoint hulls, since the union of a connected chain of overlapping intervals is its interval hull. The hull itself is admissible exactly when its deepest cell (a,b−a−1) is. These hulls attain the smallest union and uniquely minimize area, since every cover must contain each hull triangle. They need not minimize piece count. If tiles are also forbidden to touch each other's base ends, merge abutting intervals as well.

This is a local-to-global result for an arbitrary infinite orange pattern, not a prime-frequency assumption. For a positive fixed slope, even an unbounded component has a **finite** obstruction: take a finite chain from a member containing its leftmost column to one far enough right. Consequently an admissible disjoint infinite cover exists iff every finite subset is admissible. Checking only individual orange cells is insufficient. As a small mechanism for forcing components: in any finite nonconstant top block consisting entirely of positive multiples of m≥2, every interior cut is crossed by an orange interval. If the adjacent values differ, use their difference. If they lie in a constant run, extend to the nearest distinct value on either available end; the difference row on that interval has just one nonzero value, on one end, and its apex retains that value, a multiple of m. This observation does not assert that the actual primes have such blocks long enough to violate a given asymptotic wedge.

## What the actual primes do

- The two pictured cells (21,7) and (24,8) have bases [21,29) and [24,33). They already touch the strict triple boundary individually. Even allowing boundary contact, disjointness forces a common base containing [21,33), whose deepest cell is (21,11), outside the triple wedge.
- There is a sharper two-cell obstruction that does **not** use any boundary contact: (22,1) has half-height 2 and (23,7) has half-height 4. They lie strictly inside x>3t. The bases [22,24) and [23,31) share column 23; their hull forces the cell (22,8) into the cover, but 22<24. These two already occur before the odd prime at index 31; adding more primes cannot repair the obstruction.
- Direct prime replay of the 159-by-50 rectangle gives 505 orange cells and 19 overlap-component hulls, total minimum disjoint area 4,174. The restrictive component is [37,73), with deepest cell (37,35). The strongest through-origin slope on this **finite** disjoint cover is 37/35 if boundary touching is allowed; a strict boundary requires slope smaller than 37/35. Unit slope works on this rectangle. None of these finite facts proves the infinite unit wedge or Gilbreath.

Thus the literal nonoverlapping full-triangle formulation already fails for the sharp wedge, even if every orange cell used in the test is strictly interior. A proof of the sharp orange bound cannot be based on that stronger formulation.

## A disjoint infinite alternative and meaningful arithmetic colors

Use [the saved causal source model](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md). For every orange child mark its larger parent. It is unique and orange; following it ends at a unique top gap s. Its sibling height is a nonnegative toll. Each source's owned orange cells form a rooted tree in the parent-edge graph, and distinct trees are disjoint. No artificial corners have to be filled. This is the appropriate disjoint alternative if full geometric triangles are not mandatory; it is not a proof that these trees stay inside the wedge.

Separate three marks, rather than paint all those cells one color:

1. **Wedge sheet:** at a cell of interval [x,x+t+1), store the two distances s−x and x+t−s to the marked source. Their unordered pair is a folded wedge address; retain which side is which and the parent step to preserve the branch. This is the mechanism of the [1/8 wedge decoder](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/README.md), not a literal equality with its eight-sheet orbit.
2. **Arithmetic color:** for an odd table modulus m, label each parent step by the affine translation u↦u−j mod m, where j is the sibling toll. The product of these marked maps transports the source height exactly into the cell's residue. When parent and child heights are units, there is also the multiplicative factor h_child/h_parent=1−j/h_parent modulo m. These factors telescope to h_cell/h_source. If a prime divisor of m divides a height, retain that factor as unavailable and use the additive translation there, not illegal division. CRT combines the colors with the *same* branch word, as in the [odd-table Collatz proof](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/odd_euler_product_collatz_returns_20261204/README.md). This is an exact arithmetic dictionary, not a conjugacy.
3. **Integer budget:** mark physical clearance x−3t separately from arithmetic residue. If the source height is H and the path's toll residues are j_i mod m, then any supposed orange descendant must satisfy Σ least_nonnegative(j_i mod m)≤H−2. Nonnegative integer tolls give the inequality one step at a time. This rejection test can use a suitable CRT product without recovering every toll, but requires an actual upper bound on H. A fixed odd palette plus comparison marks cannot replace this bound: scaling an entire tape by 1+km preserves all comparisons and residues modulo m, while positive binary cells can become orange. This counterexample does not preserve a separately certified integer wall at height one.

The two contacts test these distinctions. Both arise from the gap 113→127 at s=28, starting at H=7. Their forward toll lists are (2,1,0,0,0,1,1) and (2,1,0,0,0,0,1,1). Both spend 5 and end at 2; their wedge offsets are (7,0) and (4,4). Their odd-table factor mod 11 is 2/7=5, but the route addresses are different. Modulo 5 both pass through a nonunit after the first step: this is a concrete reason not to require a multiplicative factor everywhere.

## Square-sum and knight-tour port ledger

At square-sum size 15 the only repair opens the 5-cycle at edge 1–3, leaving endpoints 8 and 9. Sizes 16 and 17 use those two distinct endpoint slots; size 23 instead has a three-route theta gate, where the prospective fourth choice consumes port 2 twice. These are exact from the [square-sum 23 source](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_23_theta_nested_f1_projective_gate_20261208.md). The heights/depth labels 7 and 8 reappear there in the 7-edge branch and the 8-cycle, but the pairs 21+7=28 and 24+8=32 are **not** square-sum edges. Their arithmetic here names the rightmost input column, and only the first is the physical source; the second still comes from 28. In the knight-tour ledger the 12-cell ghost and its complement need individually legal endpoint paths *and* legal simultaneous joins. [Five remaining splits fail joint closure](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md). These are exact port constraints in different carriers. In our model column 23 is literally a shared base cell in the strict-interior obstruction, not a square-sum endpoint theorem exported to primes.

## Replay

The replay uses actual consecutive primes (simple sieve), not image extraction or an admissibility wheel. Cell-depth pairs in the output are in x,t coordinates.

```javascript
function primes(n){
 let sieve=Array(n+1).fill(true);for(let p=2;p*p<=n;p++)if(sieve[p])for(let i=p*p;i<=n;i+=p)sieve[i]=false;
 return Array.from({length:n-2},(_,i)=>i+3).filter(i=>sieve[i]);
}
function cells(P){
 const G=P.slice(1).map((p,i)=>(p-P[i])/2);
 let a=G.map((h,s)=>({h,s,toll:[]}));
 const out=[];
 for(let t=0;a.length&&a.some(o=>o.h>=2);t++){
  a.forEach((o,x)=>{if(o.h>=2)out.push({...o,x,t,a:x,b:x+t+1})});
  a=a.slice(1).map((v,i)=>{const u=a[i],big=u.h>=v.h?u:v,small=big===u?v:u;return {h:big.h-small.h,s:big.s,toll:[...big.toll,small.h]}});
 }
 return out;
}
function merge(A,closed=false){
 const B=[];
 for(const o of A.slice().sort((u,v)=>u.a-v.a||v.b-u.b)){
  let r=B.at(-1);
  if(r&&(o.a<r.b||closed&&o.a===r.b)){r.b=Math.max(r.b,o.b);r.n++;}else B.push({a:o.a,b:o.b,n:1});
 }
 return B;
}
const P=primes(1800),out=cells(P), A=out.filter(o=>o.x<159&&o.t<50),C=merge(A);
const ratio=(a,b)=>b>a+1?a/(b-a-1):Infinity;
const badPair=(s,strict)=>{const U=A.filter(o=>strict?o.x>s*o.t:o.x>=s*o.t);let best=null;for(let u of U)for(let v of U){
 if(u.x>=v.x || u.b<=v.a || u.b>=v.b)continue;
 let t=v.b-u.a-1;
 if(!(strict?u.a<=s*t:u.a<s*t))continue;
 if(!best||v.b<best.v.b||v.b===best.v.b&&t<best.t)best={u,v,t};
 }return best;};
console.log({count:A.length,C,closed:merge(A,true), area:C.reduce((z,o)=>z+(o.b-o.a)*(o.b-o.a+1)/2,0),slope:Math.min(...C.map(o=>ratio(o.a,o.b))),pair:badPair(3,true),pairUnit:badPair(1,true),marks:A.filter(o=>o.x===21&&o.t===7||o.x===24&&o.t===8),ps:[P[21],P[28],P[29],P[31],P[32],P[33]]});
```
