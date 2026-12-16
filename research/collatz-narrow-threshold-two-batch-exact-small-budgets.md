# Exact two-batch threshold budgets from a local chain recurrence

The [two-batch leading law](https://github.com/eliottcassidy2000/math/blob/feca12fbe1ad643e60cfb466c911104589f61fed/research/collatz-narrow-rail-two-batch-constant-one-lie.md) leaves a finite additive window. For board counts 2,4,8,16,32,64,128 the exact two-batch budgets are **3,5,9,15,23,34,49**, respectively, both for alternating-class detection and for location.

Write x_i for the number of internal cuts of first-batch block i. Use each separator once (light) or twice (heavy). On an honest first word for block i, the exact minimum second-batch cost is
```
3 x_i + sum (x_j+2) over adjacent blocks j across light separators.
```
Indeed adjacent pairs inside an honest block require three copies of their cut. In either accessible neighbor their lie is spent, so adjacent pairs require one. At their common boundary the two candidate worlds have one and zero lies remaining respectively, and need two further copies of that threshold. These constraints suffice for all pairs because thresholds separating any two orders are exactly their intervening cuts. Distances are required only between unlike labels, but adjacent orders always have unlike labels, so detection has the same lower bound.

An invalid first word allows at most two blocks, both with their lie spent, and then at most x_i+x_j+1 cuts locate the order (a lone block needs just x_i). If both blocks are possible, their honest words differ in at most two first replies. So they either straddle one heavy separator or two consecutive light separators. In the latter case the middle block's honest-branch cost already dominates x_i+x_j+1. In the heavy case, x_i+x_j+1≤max(3x_i,3x_j) except when both are zero, when one further copy suffices. Thus the worst second-batch budget is exactly the maximum of 1 and the honest-branch costs, except the degenerate no-fault-free-demand situation where the lower bound is still one for N≥2: if every block is a singleton and every separator is heavy, a split response at any double-read separator leaves two candidate orders. Three or more first copies never improve the optimum: replacing a triple by a double may introduce only this invalid-word ambiguity at that same cut, always covered by the maximum with one. Hence the recurrence can restrict separator weights to 1 and 2 with the three-copy allowance.

The dynamic program below tests candidate total cost T and first-batch budget b. At a prefix of blocks it remembers spent separator reads, the last block size, and its inherited left-neighbor cost. The count of covered boards is maximized for each state; any smaller desired board count can be reached by shortening positive blocks or truncating the chain, which cannot increase either batch cost. This is exact for the supplied literal bank, not a Collatz descent assertion.

```js
const solve=(N)=>{for(let T=1;T<=N*3;T++)for(let b=0;b<=T;b++){let C=T-b;if(C<1)continue;let xM=C/3|0;let M=new Map();for(let x=0;x<=xM;x++)M.set([0,x,0].join(),[x+1,[x],[]]);for(let used=0;used<=b;used++){let D=new Map();for(let [key,[s,X,types]]of M){let [u,x,lef]=key.split(",").map(Number);if(u!==used)continue;if(3*x+lef<=C&&s>=N)return {T,b:u,C,X,types};for(let type=1;type<=2;type++){if(u+type>b)continue;for(let y=0;y<=xM;y++){if(3*x+lef+(type===1?y+2:0)>C)continue;let k=[u+type,y,type===1?x+2:0].join(),v=s+y+1;if(v>(M.get(k)?.[0]??0))M.set(k,[v,[...X,y],[...types,type]]);}}}}}
}
if([2,4,8,16,32,64,128].map(n=>solve(n).T).join()!=="3,5,9,15,23,34,49")throw Error("frontier");
```
