# A 397-cell Moore coclique cannot have exactly 26 nine-contact sites

This advances [Hardy's 26–31 negative-core window](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md). For a hypothetical independent 397-set in an edge-rooted degree-57 Moore grid, the revised negative-core window is **27–31**. The argument combines forced grid geometry with a small exhaustive search. It does not rule out the 397-set or the Moore graph. The [weighted depth-two test](https://github.com/eliottcassidy2000/math/blob/2381e42e2f71b683aeb1812aac637b24e9131f96/research/moore57-grid-independence-397-negative-defect-core.md) also shows the negative core is connected.

## Force the 26-site board

Write D for the nine-contact sites and assume |D|=26. Hardy's bank budget eliminates positive excess on either head bank at this size, so each bank has five zero-defect lines. Every clean line contains at least five sites of D. Any other line has head defect 1. Each vertex of D has degree at least 4 plus the defects of its two heads, by the contact equation.

The intersection of the clean rows and columns contains at least 25+25−26=24 sites of D. If it contains 25, the single outside site has at most four rectangle neighbors when it shares a clean row or column (but needs five), and at most five when both lines are dirty (but needs six).

Thus the clean rectangle has exactly 24 sites. Put the hole at (0,0). Exactly one site a lies in a clean row but dirty column, and exactly one site b lies in a dirty row but clean column: this follows by equality in the two counts of 25. The deficient row and column must contain those sites, hence a=(0,5), b=(5,0) after naming the dirty lines. Each site needs five negative neighbors, and has at most four in the rectangle, so a and b are adjacent, both degree five.

The other neighbors of a occupy the four clean rows different from 0 and cannot be in column 0 (they would share a column head with b and simultaneously have the two-step path through a). They form a transversal A of the central 4×4 square. Likewise the other neighbors of b form a transversal B of that square. They are disjoint since ab is an edge. Write X for the four remaining sites in row 0, Y for those in column 0, and C for the eight unmarked positions in the central square.

## Force the search ports

The radius-two ball of a uses 1+sum of its five neighbors' degrees; each of four A-neighbors has degree at least four and b has degree five, so the size is at least 22. It avoids the other four sites in row 0 (those pairs already have a common head). Hence the size is exactly 22, and every member of A has degree four. The same gives degree four on B.

No edges join A to B (they would close a square with ab); no edges are internal to A or B. Since all Y are at distance at most two from a and none is adjacent to b, each Y meets exactly one A. Each A meets at most one Y, so these edges are a perfect matching. The symmetric conclusion is a matching between B and X. Every X and Y has degree four (neither meets a or b, so all neighbors are in the clean rectangle). Every X must have a neighbor in each of its four other clean columns, including column 0, hence X–Y is a matching. A cannot meet X and B cannot meet Y because a or b would be a second common neighbor for a pair on one line. Thus each X and Y has exactly two neighbors in C. As each site of C can meet at most one X and one Y, all of them do so. Each C also meets exactly one A and one B: it is reached within two steps from both a and b, and cannot have two of the same kind. These are four C-neighbors in different clean rows, exhausting its allowed degree (it cannot meet a or b).

Use simultaneous reindexing of the four nonzero rows and columns to take A on the diagonal; B is then a derangement, of type 2+2 or 4. For each type enumerate the three required perfect matchings A–Y, B–X and X–Y, followed by one neighbor in A,B,X,Y for each site of C. The only pruning is forbidden same-line edges, forbidden two-step paths within a line, triangles, repeated common neighbors, and the forced degree ceiling four. Hence this search is necessary-only and cannot discard a valid completion. Both derangement types fail, after 280 and 260 admissible three-matching choices respectively. This is a matching sieve on a named board, not a computation over hypothetical 3250-vertex graphs.

## Reproduction

Run the following in Node after replacing the final text call with console.log. The counters are partial complete A–Y choices, complete choices of both of the first two matchings, complete choices of all three, leaves presented to the C pass, and final completions. The counters are (9,81,280,280,0) and (9,81,260,260,0).

```js
function solve(pi){
const V=[[0,5,"a"],[5,0,"b"]];for(let r=0;r<5;r++)for(let c=0;c<5;c++){if(!r&&!c)continue;V.push([r,c,!r?"X":!c?"Y":r===c?"A":pi[r-1]+1===c?"B":"C"]);}
const ids=l=>V.flatMap((v,i)=>v[2]===l?[i]:[]);
const [a,b]=[0,1], A=ids("A"),B=ids("B"),X=ids("X"),Y=ids("Y"),C=ids("C");
const adj=V.map(()=>new Set()),done=[0,0,0,0,0];let found=null;
function coords(i,j){return V[i][0]!==V[j][0]&&V[i][1]!==V[j][1]}
function common(i,j){for(const k of adj[i])if(adj[j].has(k))return true;return false;}
function add(i,j){if(!coords(i,j)||adj[i].has(j)||common(i,j))return false;
for(const k of adj[i])if(!coords(j,k)||common(j,k))return false;
for(const k of adj[j])if(!coords(i,k)||common(i,k))return false;
adj[i].add(j);adj[j].add(i);return true;}
function rem(i,j){adj[i].delete(j);adj[j].delete(i);}
if(!add(a,b)||A.some(i=>!add(a,i))||B.some(i=>!add(b,i)))throw Error("initial");
function matching(U,W,step,callback){
 if(found)return;
 if(!U.length){if(step>=0)done[step]++;callback();return;}
 const [u,...tail]=U;
 for(let k=0;k<W.length;k++){const v=W[k];if(add(u,v)){matching(tail,W.filter((_,j)=>j!==k),step,callback);rem(u,v);}}
}
function finish(k){
 if(found)return;
 if(k===C.length){done[4]++;found=adj.map(x=>[...x]);return;}
 const c=C[k];
 function ports(l){if(l===4){finish(k+1);return;}
 const U=[A,B,X,Y][l];for(const u of U)if(adj[u].size<4&&add(c,u)){ports(l+1);rem(c,u);}
 }
 ports(0);
}
matching(A,Y,0,()=>matching(B,X,1,()=>matching(X,Y,2,()=>{done[3]++;finish(0);})));
return {pi,done,found};
}
for(const pi of [[1,0,3,2],[1,2,3,0]])text(solve(pi));
```
