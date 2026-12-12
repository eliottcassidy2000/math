# An induced matching across every rooted Moore branch

Every diameter-two Moore graph of degree d≥3 has an induced matching of size d. More strongly, at each root one can choose one parent-to-leaf edge in every branch, with all d edges induced. This improves the group-theoretic universal free retract from d−1 to d whenever d≥4 (and does not compete with the explicit larger Hoffman–Singleton matching).

Between any two leaf branches the cotree edges form a perfect matching, by girth five and degree d. Choose three branches A,B,C. Reserve C for last. Pick any leaf z of C; choose its unique neighbors x in A and y in B. These two leaves are nonadjacent or z,x,y would be a triangle. Now fill the other d−3 branches greedily: each earlier leaf rules out just one of the d−1 choices, and at most d−2 leaves were chosen at any intermediate step. In C, x and y rule out the *same* leaf z. So even at the last step only d−2 leaves can be ruled out. The resulting leaves are independent. Their parents are independent, and a leaf is adjacent only to its own parent among first-level vertices. Thus selecting all parent-to-chosen-leaf edges is an induced matching. The last step uses actual forbidden-triangle holonomy, not a counting heuristic.

An easier construction of just the size is to choose the entire leaf matching between branches A,B and add the root-to-parent edge of any third branch. The transversal argument proves the more constrained parent-to-leaf version.

For a degree-d Moore graph, an edge lies in (d−1)^2 pentagons: choose the next neighbor at both endpoints, and the two selected neighbors have a unique middle common neighbor, since a direct edge would make a four-cycle. There are d(d²+1)(d−1)^2/10 pentagons. For d≥4 this exceeds d(d−1)^2, hence our matching leaves an unhit pentagon. (This strict inequality is not true at d=3.)

To see the retract for a general induced matching of s edges with an unhit pentagon, give each selected edge its own involution and all other edges a shared involution. Read a based walk as its edge word in the free product of s+1 involutions. Every original pentagon contains at most one selected edge, so a pentagon projects to an involution and its square to the identity. The map preserves parity. There are unmarked paths to base all the lifts: deleting selected edges leaves connectivity, since a selected edge has a pentagon with four unmarked edges as an alternate route. Based unhit pentagons give the shared involution, and based pentagons through the selected edges give their involutions up to conjugation by the shared one. These lifts are involutions in the squared-pentagon presentation, and correcting by the shared lift gives a section. Passing to even subgroups gives a free retract F_s.

So if a degree-57 Moore graph exists, there is an explicit rooted algorithm for 57 independent free generators in the return group. No adjacency search beyond its Moore branches, nor an equality case of the spectral bound, is needed. At 57 the upper bound 225 for induced matchings and the universal lower bound 57 are separate results.

## Replay on Petersen and Hoffman–Singleton


```js
function transversal(A){
 let N=A.map(x=>new Set(x)),br=A[0].map(p=>A[p].filter(x=>x!==0)),d=br.length;
 let z=br[2][0],x=br[0].find(v=>N[z].has(v)),y=br[1].find(v=>N[z].has(v));
 let P=[x,y];for(let i=3;i<d;i++)P[i]=br[i].find(v=>P.every(w=>!N[w].has(v)));
 P[2]=br[2].find(v=>P.every(w=>!N[w].has(v)));
 if(P.some((v,i)=>!br[i].includes(v)||P.some((w,j)=>i!==j&&N[v].has(w))))throw Error('not a transversal');
 console.log(A[0].map((v,i)=>[v,P[i]]));
}
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push((1<<i)|(1<<j));
transversal(pairs.map((b,i)=>pairs.map((a,j)=>a&b?-1:j).filter(x=>x>=0)));
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
transversal(H);
```
