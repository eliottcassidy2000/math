# The exact Pythagorean seam of two Gilbreath edges

Compare two named Gilbreath tapes at each cell. Write their ordered heights as (m+d,m−d), where m is the center and d the signed half-difference. Do not quotient the two tapes separately at each cell. A Gilbreath update applied to parent cells x,y gives
```
M = max(|m_x−m_y|, |d_x−d_y|),
D = sgn((m_x−m_y)(d_x−d_y)) min(|m_x−m_y|, |d_x−d_y|).
```
This follows from the sum and difference of |a+b| and |a−b|. In particular M²+D²=(m_x−m_y)²+(d_x−d_y)². After forgetting the global tape name, the local pair lives in M>=|D|>=0, the 45-degree fundamental wedge of the two-coordinate signed-permutation group. That gives a literal Pythagorean wedge, not a claim of a dynamical equivalence with the Collatz multiplication-table wedge.

## Which bit cannot be discarded?

If both parent half-differences are nonzero, their relative orientation is necessary and sufficient for the unordered child height pair. Equal orientation uses | |d_x|−|d_y| |; opposite orientation uses |d_x|+|d_y|. These values differ, and the sorted pair (M,|D|) distinguishes them even when the center difference vanishes. If either parent half-difference is zero, no bit is needed. For example, two unordered parents {0,2}, {0,2} can give {0,0} or {2,2}. The two readings cannot be interchanged by a single global swap of the tape labels.

For a static network of named pair probes, form the graph of tested parent comparisons with both discrepancies nonzero. The relative signs lie in its cut space: along any cycle their product is +1, and this condition is sufficient by assigning one sign per connected component and propagating along a spanning forest. There are 2^(v−c) distinct complete lists of unordered child responses, so exactly v−c binary orientation reads are necessary and sufficient in that network. This extremal assertion allows arbitrary signed labeled pairs at its input vertices; it does not assert that all such pairings can occur along one actual prime-driven array.

There is also an exact transfer law for the size of the discrepancy. Define the local absorption
```
E = (|d_x−d_y| − |m_x−m_y|)_+.
```
Then |D|=|d_x−d_y|−E and M=|m_x−m_y|+E. The excess does not disappear from the unordered two-cell data: it is transferred to the center. If only one parent carries a unit discrepancy, E is one exactly when the incoming common height is its midpoint. Otherwise the unit survives. In a right-edge append starting with one discrepant old site, the affected outputs form a single contiguous interval; after the first output of equal values, all later parents agree in both tapes and the update stays equal.

## Replay on the actual overlapping-omission cue

Start at odd prime 3. Compare omission sets {53,59} and {59,61}. At 103 the entire sole mismatch is (0,2) at depth 8. In the next appended edge the common feeding height at the seam is 0; it stays (0,2) at depth 9 at 107. Again height 0 keeps it (0,2) at depth 10 at 109. The feeding height at 113 is 1. The two outputs become (1,1), and the entire remaining edge agrees. The merged edge need not be binary. This certifies the reported sequence of named positions, not that reconciling one pair certifies arbitrary prime trajectories.

```js
const P=[];for(let j=3;j<=113;j+=2)if(!P.some(p=>p*p<=j&&j%p===0))P.push(j);
function play(skip){let A=[],p=3,R={};for(const q of P.slice(1))if(!skip.includes(q)){
 let h=(q-p)/2, B=[h];for(const a of A)B.push(h=Math.abs(h-a));
 A=B;p=q;R[q]=A;
}return R;}
const a=play([53,59]),b=play([59,61]);
const r=[[103,107,8],[107,109,9],[109,113,10]].map(([p,q,j])=>{
 if(a[p].filter((v,k)=>v!==b[p][k]).length!==1||a[p][j]!==0||b[p][j]!==2)throw Error(p);
 return [a[q][j],b[q][j],a[q][j+1],b[q][j+1]];
});
if(JSON.stringify(r)!=="[[0,0,0,2],[0,0,0,2],[1,1,1,1]]"||a[113].join()!==b[113].join())throw Error(r);
```
Archive lenses: [quartic tournament gauges](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde) motivate the relative sign and spanning forest, [overlap-hidden bits](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) explain why separate unordered endpoints miss the seam, and [square-sum terminal roles](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) motivate following the marked cell instead of an unmarked maximum.
