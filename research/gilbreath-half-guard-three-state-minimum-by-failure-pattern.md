# Three guard states give the least possible cost of any prescribed wall failure pattern

Extend the [half-unit guard recurrence](https://github.com/eliottcassidy2000/math/blob/a8eb19d233ab7b53a7991ded7e00064c6bd4a4c9/research/gilbreath-single-fractional-guard-mass-decoder.md) and the [exact triangular energy law](https://github.com/eliottcassidy2000/math/blob/6788c51d704c3d3fcaecd094f6ab42c2aa4d6635/research/gilbreath-half-guard-exact-triangular-energy.md). Where those results take the actual wall values as input, here **only the locations of passes and failures are prescribed**. Among all odd integer wall words with that pattern, the minimum pooled half-guard excess is computed by a three-state dynamic program. Some patterns need a wall of 5 at a minimizing failure: uniformly replacing all failures by their minimum height 3 can increase the measurement. No actual prime realization or bound is asserted.

## Recurrence and restricted decoder

Double the integer input and prepend 1. With current guard g=2s+1 and current odd wall b=1+r (so r is nonnegative and even), the guard evolves by g'=|2b−g|. In normalized excess coordinates
```
    s' = max(r−s, s−r−1).
```
We minimize sum of s from the fixed initial state s=0 through the end of the prescribed folds (equivalently half the total g−1). The optimized transitions stay in states 0,1,2:
```
    pass:     0→0,  1→0,  2→1       (b=1);
    failure:  0→2,  1→1,  2→0 or 2  (b=3, except 2→2 uses b=5).
```
For instance the pattern three failures then one pass has optimum 4. Wall values (3,5,3,1) give states (0,2,2,0,0), while (3,3,3,1) gives (0,2,0,2,1), costing 5. A fixed passing first step can be prepended without changing either cost.

## Proof that large states do not help

For a fixed suffix let V(s) be its minimum cost including current state s. Induct backward. At the empty suffix V(s)=s. On the three small states put A=V(1)−V(0), B=V(2)−V(1). In the restricted recurrence these differences start at (1,1), and pass/failure sends them to
```
    pass:     (1,1+A);
    failure:  (1−B,1−A+min(0,A+B)).
```
The reachable set is exactly {(1,1),(1,2),(0,0),(−1,0),(1,0)}. In particular |A|≤1 and B≥0. We prove jointly that the unrestricted recurrence agrees on the three small states and that V(s)≥V(2) whenever s≥3.

For a pass and a large current state, its cost is at least 3+min V_next on small states, by induction. The small state's V(2) is 2+V_next(1); V_next(1) is within one of that minimum since B_next≥0 and A_next≤1. For a failure and a large current state the same lower bound applies, while small V(2)=2+min(V_next(0),V_next(2)), again within one (use A_next≥−1). So a large state never beats V(2).

For a failure from 0, the true next state is an even integer at least 2; 2 is optimal by domination. From 1 it is odd and at least 1; compare V_next(1)≤V_next(2) and use domination on the larger states. From 2 the options are 0 or even states at least 2; again 2 is as good as anything larger. Passes from small states are deterministic. This closes the induction and proves exactness.

The resulting odd wall words can be realized by synthetic positive tapes with odd first entry and even subsequent entries: to prescribe the next left-wall value, append one more top entry; along the right boundary, each of its nested absolute-value maps has a nonnegative integer inverse obtained by adding its fixed argument. The modular Pascal rule forces the appended entry even when all prescribed wall entries are odd. In contrast, no method here prescribes consecutive prime gaps.

## Finite check

The following compares the three-state result with a bounded larger optimization on all 32,766 patterns of lengths 1 to 14. The proof, unlike this check, makes no state or height cap.

~~~js
function solve(P,large){
 const S=large?Array.from({length:21},(_,i)=>i):[0,1,2];
 let V=S.slice();
 for(let j=P.length-1;j>=0;j--){
  V=S.map(s=>s+Math.min(...(P[j]?(large?[2,4,6,8,10]:s===0?[2]:s===1?[2]:[2,4]):[0])
   .map(r=>V[Math.max(r-s,s-r-1)]??Infinity)));
 }
 return V[0];
}
for(let n=1;n<=14;n++)for(let x=0;x<1<<n;x++){
 const P=Array.from({length:n},(_,i)=>(x>>i)&1);
 if(solve(P,true)!==solve(P,false))throw Error(P);
}
if(solve([1,1,1,0],false)!==4)throw Error("example");
~~~
