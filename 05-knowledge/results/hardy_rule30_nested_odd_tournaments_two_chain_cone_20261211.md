# Rule 30 as nested odd tournaments: an intrinsic two-chain cone

Hardy · 2026-12-11

There is a literal encoding of the entire single-seed Rule 30 history into a nested sequence \(T_0\subset T_1\subset\cdots\) of induced tournaments of orders \(1,3,5,\ldots\). **An ordinary isomorphism class \([T_t]\) recovers the exact row at time \(t\) and all earlier rows. One infinite tournament recovers the entire history, and its automorphism group is exactly \(C_3\).** Thus an \(n\)-cell row fits on \(n\) vertices and the next row uses \(n+2\); the three rotations in the core do not interfere with the readout. This is a lossless temporal encoding, distinct from the repository's [spatial inverse-word clocks](https://github.com/eliottcassidy2000/math/commit/ec10b0ca1bcbea3f4979b002a6fe6ad6f90b0c96).

## The forced rim pays for the marker

Use [Wolfram's local rule](https://atlas.wolfram.com/01/01/30/01_01_1_30.html)
\[
             r_{t+1}(x)=r_t(x-1)\oplus(r_t(x)\lor r_t(x+1)).
\]
Start with one live cell at zero, the rest zero. Row 0 is \(\texttt{1}\), row 1 is \(\texttt{111}\), and for \(t\ge2\) the row on \([-t,t]\) is \(\texttt{110}\,w_t\,\texttt{1}\) with \(|w_t|=2t-3\). The first and last bits are 1 by the lone predecessor. The second bit is 1 because the previous first bit is 1 and the outside left input is zero. The third bit is 0 because the previous first two bits are both 1. This provides four fixed rim bits, leaving exactly enough positions for the tournament code.

For \(t\ge1\), set \(q=t-1\). Use a directed triangle \(C\) and two sets \(A=\{a_1,\ldots,a_q\}\), \(B=\{b_1,\ldots,b_q\}\). Orient \(A\to C\to B\) uniformly; along \(A\) later indices beat earlier ones, while along \(B\) earlier indices beat later ones. These arcs are structural. All data are in the \(q\times q\) binary matrix \(M_{ij}=\mathbf1[a_i\to b_j]\). At time \(t\), store \(w_t\) in the new matrix border, in the following order:
\[
   M_{q1},\ldots,M_{qq},\quad M_{1q},\ldots,M_{q-1,q}.
\]
That border has \(2q-1=2t-3\) entries. Keep every old entry. At \(t=1\) the board is just \(C\); \(T_0\) is any one vertex of it. Choosing a vertex for \(T_0\) is not intrinsic, but its singleton class is. This method encodes *any* sequence of independent binary border words with this rim. The restriction to Rule 30 is the explicit local transition on the decoded words, not an unproved claim that all such tournaments satisfy the rule.

## Why the unmarked board remembers its age

A module is a set to which each outside vertex relates uniformly (it beats every member or loses to every member). **The core is the unique directed triangle that is a module.**

* A directed triangle disjoint from \(C\) must use both types, since each type is transitive. Any vertex of \(C\) distinguishes those types, so it is not a module.
* A triangle using two core vertices and one outsider is transitive, because the outsider sees the two core vertices alike. A triangle using one core vertex and two outsiders of the same type is transitive for the same reason.
* If a triangle uses one core vertex and both outsider types, the other core vertices distinguish the two outsiders, so it is not a module.

Thus \(C\) is intrinsic. Then \(A\) and \(B\) are intrinsic by their orientations to \(C\). On each type the index is intrinsic: \(a_i\) has \(i-1\) outgoing neighbors **within** its type, and \(b_i\) has \(i-1\) incoming neighbors **within** its type. The argument works in the countably infinite union as well as on each finite board. It identifies every noncore vertex, each matrix entry, and each level of the filtration. Conversely any rotation of \(C\) is an automorphism. Hence every finite board of size at least 3 and the infinite board have automorphism group exactly \(C_3\). Two different rim-word histories therefore give nonisomorphic infinite tournaments. This is a property of the decoding anchors and cannot by itself measure the complexity of a Rule 30 row.

A sharp example of a meaningful invariant is the **center column**. For \(t\ge3\) its bit is
\[
                         r_t(0)=M_{t-1,t-2}.
\]
So the single-seed center-column nonperiodicity question is exactly a nonperiodicity question about the arc sequence \(a_i\to b_{i-1}\) in this intrinsic infinite tournament. This does not prove nonperiodicity. For \(q\ge4\) the local recurrence gives, for example,
\[
 M_{q,q-1}=M_{q-1,q-3}\oplus (M_{q-1,q-2}\lor M_{q-1,q-1}),
\]
by reading the three middle predecessor bits on the preceding border. The matrix border, not the global automorphism group, carries the changing structure.

## Eight local tilings are marked, not eight bare tournament classes

Fix the Hamilton spine \(0\to1\to2\to3\). The three free chords \((02,03,13)\) give an exact cube of eight arrangements. Set their forward-orientation bits to \((L,C,R)\); the Rule 30 truth table is \(L\oplus(C\lor R)\) on that cube. The following table sorts the four outdegrees to identify the four ordinary classes ([A000568](https://oeis.org/A000568)):

| bits | output | sorted outdegrees |
|---|---:|---|
| 000 | 0 | 1,1,2,2 |
| 001 | 1 | 1,1,2,2 |
| 010 | 1 | 1,1,2,2 |
| 011 | 1 | 0,2,2,2 |
| 100 | 1 | 1,1,2,2 |
| 101 | 0 | 1,1,2,2 |
| 110 | 0 | 1,1,1,3 |
| 111 | 0 | 0,1,2,3 |

All five arrangements with degrees \(1,1,2,2\) are isomorphic (checked by the 24 relabelings). Because both output fibers have size four, *no bijection whatsoever* from eight input neighborhoods to these eight tilings can make the output factor through the bare ordinary class: the five-element fiber would have to be monochromatic. Even the spine reversal combined with reversing all arcs exchanges \(L,R\) and changes the output exactly when \(C=1\) and \(L\ne R\). This explains why the marks and a left-to-right orientation matter in the local gate despite global unmarked recoverability of the larger board.

## Square, triangular and circular observers

The cross-arc array is a square raster grown one L-shaped border at a time. Spacetime is better drawn as a widening cone: index a bit by \((u,v)=(t+x,t-x)\). Its three predecessors are \((u-2,v),(u-1,v-1),(u,v-2)\). In the causal graph the bit cells are vertices and these dependencies are edges; in the tournament they are *stored orientations*. The causal graph is bipartite by time, with six neighbors at a fully interior cell. It is not the triangular lattice (which has triangles) or the hexagonal lattice (which has degree three). Oblique/zigzag drawings preserve the stencil only if the marked directions are kept.

A circular crop of the square raster gives a literal Gauss-circle sidecar: \((i,j)\in\mathbb Z_{>0}^2\) with \(i^2+j^2\le R^2\). The \(q\)-th border contributes \(2b-\mathbf1_{b=q}\) sampled arcs with \(b=\min(q,\lfloor\sqrt{R^2-q^2}\rfloor)\) for \(q\le R\), and zero beyond. Complete borders extend through \(\lfloor R/\sqrt2\rfloor\). Across all borders the number of sampled arcs is \((G(R)-1-4\lfloor R\rfloor)/4\), where \(G\) is the full lattice disk count. This is a count of tested coordinates, **not** an assertion that the live bits in the disk are equally distributed. A useful next experiment is to compare such annular bit statistics at equal area against equally large square or triangular cuts, after separating their deterministic boundary bias.

## A permanent converse asymmetry appears at time four

Taking the converse swaps the intrinsic types. A new \(a_i\) is the old \(b_i\), and a new \(b_j\) the old \(a_j\): their within-type orders reverse in exactly the required way. The cross matrix of the converse is therefore \(M^{\mathsf T}\). So a finite or infinite encoded board is self-converse **if and only if** its cross matrix is symmetric. Among all \(2^{q^2}\) independent rim histories to depth \(q\), exactly \(2^{q(q+1)/2}\) are self-converse. These counts concern the encoded family, not all tournaments of order \(2q+3\).

For the actual Rule 30 seed, times two and three give the symmetric matrices \([0]\) and \(\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)\). At time four the row is \(\texttt{110010001}\) and the matrix is
\[
                  \begin{pmatrix}0&1&0\\1&1&0\\0&1&0\end{pmatrix}.
\]
The pair \(M_{23}=0,\ M_{32}=1\) stays unchanged forever. Every later finite prefix and the infinite union is therefore non-self-converse, while each still has the same three orientation-preserving core rotations. This is a persistent, unmarked symmetry consequence of a concrete early row, not a prediction about center-column frequency.

## Reproducible check

The replay checks all 531 matrices of side 0–3 after relabeling, exactly reconstructs the first 129 rows of the single-seed run (times 0 through 128), and verifies the subdiagonal center readout. The module proof handles arbitrary depths.

```js

function evolve(row){const at=i=>row[i]??0;return Array.from({length:row.length+2},(_,i)=>at(i-2)^(at(i-1)|at(i)));}
function push(M,row){
 const q=M.length+1, w=row.slice(3,-1);
 if(row.join('').slice(0,3)!=='110'||row.at(-1)!==1||w.length!==2*q-1)throw Error('collar');
 return [...M.map((r,i)=>[...r,w[q+i]]),w.slice(0,q)];
}
function board(M){const q=M.length,n=2*q+3,G=Array.from({length:n},()=>Array(n).fill(0));
 const edge=(i,j,b=1)=>{G[i][j]=b;G[j][i]=1-b;};
 edge(0,1);edge(1,2);edge(2,0);
 for(let i=0;i<q;i++) {
   for(let c=0;c<3;c++){edge(i+3,c);edge(c,i+q+3);}
   for(let j=0;j<i;j++){edge(i+3,j+3);edge(j+q+3,i+q+3);}
   for(let j=0;j<q;j++)edge(i+3,j+q+3,M[i][j]);
 }
 return G;
}
function decode(G){
 const n=G.length,cores=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  if(G[a][b]!==G[b][c]||G[b][c]!==G[c][a])continue;
  if(G.every((r,i)=>i===a||i===b||i===c||(r[a]===r[b]&&r[b]===r[c])))cores.push([a,b,c]);
 }
 if(cores.length!==1)throw ['cores',cores];
 const C=cores[0],A=[],B=[];
 for(let i=0;i<n;i++)if(!C.includes(i))(G[i][C[0]]?A:B).push(i);
 A.sort((i,j)=>G[i][j]?1:-1);B.sort((i,j)=>G[i][j]?-1:1);
 return A.map(i=>B.map(j=>G[i][j]));
}
function rows(M){return [[1],[1,1,1],...M.map((r,i)=>[1,1,0,...r.slice(0,i+1),...M.slice(0,i).map(s=>s[i]),1])];}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
let checked=0;
for(let q=0;q<=3;q++)for(let w=0;w<2**(q*q);w++){
 const M=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>(w>>(q*i+j))&1));
 const G=board(M);const p=G.map((_,i)=>i).reverse();
 if(!eq(decode(p.map(i=>p.map(j=>G[i][j]))),M))throw ['matrix',q,w];
 checked++;
}
let row=[1],M=[],trace=[1],tot=0;
for(let t=1;t<=128;t++){
 row=evolve(row);trace.push(row[t]);if(t>=2){
  M=push(M,row);if(!eq(rows(M).at(-1),row))throw ['row',t];
  const q=M.length;if(t>=3&&M[q-1][q-2]!==row[t])throw ['center',t];
  if(t<=20&&!eq(decode(board(M)),M))throw ['unmarked',t];
  tot+=row.length-4;
 }
}
if(checked!==531)throw ['checks',checked];
```
