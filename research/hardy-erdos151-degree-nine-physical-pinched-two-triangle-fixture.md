# Erdős 151: a physical pinched high-face link at maximum degree nine

The normalized high-face surface guard (Hadamard and Shannon's corrected catalogues) is genuinely needed at the local graph level. Here is a 20-vertex, 61-edge K4-free graph of maximum degree nine, all pages <=4, with exactly two all-four-page triangles 012 and 034 sharing the physical vertex 0. In the link at 0, the high-site C4 is 1-2-3-4-1, with two opposite actual four-page sides 12 and 34; the intervening 23 and 41 have three pages. All five vertices 0..4 have hostile links, with bipartization defect 2. Thus splitting the pinch is not merely an artifact of the abstract link atlas. The other vertices can peel; this is NOT a counterexample to degree-nine selector existence, nor proof that pinches can survive a global minimum obstruction.

Construction: use center square collar with arms 5,6 to opposite sites 1,3 and arms 7,8 to 2,4, plus hub 9. Adjacent high sites 1,2 share exterior triple 10,11,12, with private sites 13 and14. Adjacent high sites 3,4 share exterior triple 15,16,17, with private sites18,19. Every one of the four rim links is a hostile atlas chart (degree-four spokes to center and partner, the other rim edge is three-page). The raw edge list and self-contained validation follow.

```js
const n=20,E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[1,2],[1,4],[1,5],[1,6],[1,10],[1,11],[1,12],[1,13],[2,3],[2,7],[2,8],[2,10],[2,11],[2,12],[2,14],[3,4],[3,5],[3,6],[3,15],[3,16],[3,17],[3,18],[4,7],[4,8],[4,15],[4,16],[4,17],[4,19],[5,9],[5,12],[5,13],[5,17],[5,18],[6,9],[6,13],[6,18],[7,9],[7,12],[7,14],[7,17],[7,19],[8,9],[8,14],[8,19],[10,13],[10,14],[11,13],[11,14],[15,18],[15,19],[16,18],[16,19]];
const A=Array.from({length:n},()=>Array(n).fill(0));for(let [i,j]of E)A[i][j]=A[j][i]=1;
const N=A.map(r=>r.map((x,j)=>x?j:-1).filter(j=>j>=0)),degree=N.map(r=>r.length);
const page=(i,j)=>N[i].filter(k=>A[j][k]).length;
let tri=[],high=[],k4=0,pmax=0;
for(let [i,j] of E){pmax=Math.max(pmax,page(i,j));for(let k of N[j])if(k>j&&A[i][k]){tri.push([i,j,k]);if(page(i,j)===4&&page(i,k)===4&&page(j,k)===4)high.push([i,j,k]);for(let l of N[k])if(l>k&&A[i][l]&&A[j][l])k4++}}
let defects=[];
for(let v=0;v<5;v++){let F=[];for(let i=0;i<N[v].length;i++)for(let j=i+1;j<N[v].length;j++)if(A[N[v][i]][N[v][j]])F.push([i,j]);let d=F.length;for(let b=0;b<1<<N[v].length;b++)d=Math.min(d,F.filter(([i,j])=>(b>>i&1)===(b>>j&1)).length);defects.push(d)}
console.log({n,m:E.length,maxDegree:Math.max(...degree),maxPage:pmax,k4,triangles:tri.length,high,defects,rimPages:[[1,2],[2,3],[3,4],[4,1]].map(([i,j])=>page(i,j))});
```

Expected: n=20, m=61, maxDegree=9, maxPage=4, k4=0, triangles=42, high=[[0,1,2],[0,3,4]], defects=[2,2,2,2,2], rimPages=[4,3,4,3] (using each site's actual neighborhood, not degree-four site status alone).

Derived via a partial physical-neighborhood atlas: 1,546 possible partial identifications of the two five-site exterior families. There are 766 passing the crude adjacent low-page membership filter and compatible rim-link chart checks, all with some local partial gluing. These counts are only local feasibility, not global hostile extensions; the explicit fixture above is the proof of the claimed local limitation.

## Historical splices

* [Grid-invisible pinches and lemniscate nodes](https://github.com/eliottcassidy2000/math/commit/a81a726d0e4d6e6afd13be46c553617ea58b2595): a quotient can hide a genuine point identification.
* [First-pinch localization](https://github.com/eliottcassidy2000/math/commit/1b3f977f0773bceb48211e0b1f624fcd67457332): isolate and retain the shared point rather than simply discarding the bad component.
* [Induced J-target join with one shared vertex](https://github.com/eliottcassidy2000/math/commit/e55df46629141d1755f1450e9b70b2e5c40dfc73): the named common point changes the allowed overlap budget.

Next target: a five-star simultaneous reinsertion of the two pinched triangular faces, or prove a larger removable region by forcing the outside arms into the same hostile atlas. No unrestricted claim.
