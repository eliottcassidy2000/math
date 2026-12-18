# Four equally cheap integral Petersen lifts make a tetrahedron, not a square

Continue the [exact three-switch energy census](https://github.com/eliottcassidy2000/math/blob/250ff38d420b72c36d1fa15190e5776f8dde8698/research/petersen-double-triple-switch-sharp-integer-energy-excess.md) for the marked unit-resistor split graph. The 13,689 charge classes have the following multiplicities of optimal integral flows:

| Number of optima | Charge classes | Example (x,y,z) |
|--:|--:|--|
| 1 | 10445 | (0,0,0) |
| 2 | 2548 | (0,0,4) |
| 3 | 582 | (0,0,108) |
| 4 | 114 | (0,0,17) |

Every four-way tie is affinely independent in the physical edge-current coordinates. The Gram determinant of the three difference vectors from a chosen optimum is 242 in 96 cases and 420 in 18 cases. All 12 classes at the sharp energy premium 1394/351 lie in the determinant-420 group. No four-way tie here is a pair of independent binary switches. This differs from the genuine independent squares in the [drawing portfolio chart](https://github.com/eliottcassidy2000/math/blob/83a05217ca32bf298f04e088245769d45d77a859/research/petersen-uniform-crossing-covers-fifteen-independent-switches.md).

## Exact tie certificate

Fix one certified integral optimum g. Choose dual shortest-path potentials in the residual graph (there is no negative cycle by optimality). For a difference circulation d, orient each used edge in the direction of d. The marginal cost of its first unit is 1 + 2g_e sign(d_e), and after subtracting the potential drop it is nonnegative. The real energy difference is the sum of these first reduced costs times |d_e|, plus the sum of |d_e|(|d_e|−1); the potential parts telescope. Thus every alternate optimum has |d_e|≤1 and uses only tight directed arcs. Conversely any such bounded circulation with zero energy difference is an alternate optimum. This works for any integer charges on the same graph, not only for the finite representatives.

There are exactly 139 signed circulations in the split graph with all magnitudes at most one, including zero. They are read by the six non-tree coordinates, each independently initialized in {-1,0,1}, with tree back-substitution and rejection if any tree magnitude exceeds one. The census is then exhaustive: test all 139 against an optimum in each class and take the indicated Gram determinants. Both the number and the geometry of the ties are invariant under translating charges by an integral real-optimal flow.

## Replay supplement

In the linked energy replay, insert the following before its `let max=` line:
```js

const free=E.map((_,i)=>i).filter(e=>!ts.has(e)),delta=[];
function branch(k,G){if(k<free.length){for(const a of [-1,0,1]){G[free[k]]=a;branch(k+1,G);}return;}const g=G.slice(),B=Array(N).fill(0);
for(let e of free){let [u,v]=E[e];B[u]-=g[e];B[v]+=g[e];}
for(let i=N-1;i>=1;i--){const v=order[i],[u,e]=T[v];g[e]=B[v]*(E[e][0]===v?1:-1);if(Math.abs(g[e])>1)return;B[u]+=B[v];}
delta.push(g);}
branch(0,Array(E.length).fill(0));let data={},topGram={};
const dot=(x,y)=>x.reduce((n,v,i)=>n+v*y[i],0);

let counts={},exemplars={},top=0;
```
After the excess numerator q has been computed, insert:
```js
const opt=delta.filter(w=>w.reduce((t,s,i)=>t+(s===0?0:1+2*g[i]*s),0)===0 && w.some(Boolean));
const k=1+opt.length;
counts[k]=(counts[k]??0)+1;
if(!exemplars[k])exemplars[k]=[y,b,z];
if(k===4){
 const [a,b,c]=opt, r=dot(a,a),s=dot(b,b),t=dot(c,c),u=dot(a,b),v=dot(a,c),w=dot(b,c);
 const dd=r*s*t+2*u*v*w-r*w*w-s*v*v-t*u*u;
 data[dd]=(data[dd]??0)+1;
 if(q===1394)topGram[dd]=(topGram[dd]??0)+1;
}
```
The outputs are `delta.length=139`, `counts={1:10445,2:2548,3:582,4:114}`, `data={242:96,420:18}`, `topGram={420:12}`. All operations are exact integers. The two nonzero determinants distinguish four equal-cost lifts from the four reports of a single two-bit square. No conclusion about geometric edge-length resistors is asserted.
