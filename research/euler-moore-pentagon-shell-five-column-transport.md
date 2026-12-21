# What a pentagon remembers across the diameter-two Moore rungs

For a Moore graph of degree k and diameter two, mark an actual pentagon C. Every vertex outside C touches at most one vertex of C, otherwise a triangle or square closes. Write B_i for the k−2 off-cycle neighbors of its i-th vertex, and R for all remaining vertices.

**Two shells and a five-column record.** Between B_i and B_(i±2) there is a perfect matching, and no other edges within B=∪B_i. Indeed, for b∈B_i its common neighbor with the nonadjacent cycle vertex c_(i±2) must lie in B_(i±2): no cycle vertex is both adjacent to b and to c_(i±2). For consecutive i,j a cross-edge would close a square, and within a block a triangle. Thus B is a permutation cover of the five-cycle, with one named return permutation on k−2 sheets. Each vertex of R has exactly one neighbor in each B_i, by the unique two-step path to c_i. If R is nonempty it is (k−5)-regular and has (k−2)(k−3) vertices.

Take the resulting array with rows R and five columns B_i. For consecutive i,j, the pairs absent from the two-column projection are exactly the composed matching along the unique two-step route in the B cycle. For nonconsecutive i,j they are exactly the direct matching. In the former case the named pair already has a common neighbor in B; in the latter it already has an edge. Every other pair must have exactly one common neighbor and that neighbor lies in R. Therefore any two columns list every ordered symbol pair once except for a single matching of holes.

**The exact gluing question.** Adding k−2 rows to make every two-column projection complete is possible iff the ten hole matchings are consistent on triangles: M_jl M_ij=M_il. Necessity follows by reading any new row on three columns. Sufficiency follows by identifying each column with the first via its missing matching, then adding the constant rows in those coordinates. In the Moore shell this is equivalent to the return permutation of the B cycle being the identity: the triangle of positions 0,1,2 in the B cycle uses paths of lengths 1,1,2 and is automatically consistent, but positions 0,2,4 use lengths 2,2,1 around the entire cycle, detecting its return. Conversely a trivial return globally identifies every B column and makes every missing matching diagonal. This is a signed-register distinction: knowing that each pair projection misses a matching is not enough to glue all five.

- C5 has no second shell.
- Petersen has one sheet and a five-cycle in B; R is empty.
- For the Hoffman–Singleton graph the exact replay below checks all 1260 pentagons using the standard pentagon–pentagram construction. Every B is five five-cycles, R is four five-cycles, and every missing triangle glues. Completing the 20 genuine rows with 5 formal rows gives an orthogonal array OA(25,5,5,2).
- Degree 57 would give 55 sheets and 2,970 genuine rows, with a 52-regular residual graph. A flat pentagon would give OA(3025,5,55,2) after adding 55 rows. The Hoffman–Singleton replay does not imply flatness at that rung and the resulting array alone is not a Moore construction.

**Towers and the failure of global symmetry transfer.** Petersen's S5 is complete. Hoffman–Singleton has full group G=S:2 with S=PSU(3,5) simple of order 126000. The [ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/clas/U35/) gives Out(S)=S3. The subgroup G is the preimage of an order-two subgroup of S3; its normalizer in Aut(S) is itself, because a transposition subgroup is self-normalizing in S3. Any automorphism restricts injectively to S=G' (the centralizer of S in Aut(S) is trivial), and the image is exactly that normalizer. Thus G is also complete, despite the separate exceptional S6 action in the branch holonomy chart. The [Mačaj–Širáň bound](https://www.sciencedirect.com/science/article/pii/S0024379509003735) |Aut(M57)|≤375 would force at least 9 vertex orbits and 154919 pentagon orbits. Indeed every 3-edge nonbacktracking path closes into a unique 5-cycle by its endpoints' two-step path, making nk(k−1)²/10 pentagons, or 58094400 at k=57. So one cannot assume all marked pentagons have the same local record, or read off the ordinary automorphism tower from the Moore parameters.

```js
const mod=x=>(x%5+5)%5;
const adj=Array.from({length:50},()=>[]);
function edge(i,j){adj[i].push(j);adj[j].push(i)}
const L=(i,x)=>5*i+x, R=(i,x)=>25+5*i+x;
for(let i=0;i<5;i++)for(let x=0;x<5;x++){edge(L(i,x),L(i,mod(x+1)));edge(R(i,x),R(i,mod(x+2)));for(let j=0;j<5;j++)edge(L(i,x),R(j,mod(x+i*j)));}
const profiles={};let count=0;const seams={};
function parts(a){const S=new Set(a),lens=[];for(const v of S){S.delete(v);const q=[v];for(let i=0;i<q.length;i++)for(const w of adj[q[i]])if(S.delete(w))q.push(w);lens.push(q.length)}return lens.sort((a,b)=>a-b).join()}
function dfs(p){const v=p.at(-1);if(p.length===5){if(!adj[v].includes(p[0])||p[1]>v)return;count++;const b=[...new Set(p.flatMap(x=>adj[x]))].filter(x=>!p.includes(x));const r=adj.map((_,x)=>x).filter(x=>!p.includes(x)&&!b.includes(x));const B=p.map(v=>adj[v].filter(u=>!p.includes(u)).sort((a,b)=>a-b));
const hits=B.map((C,i)=>B.map((D,j)=>i===j?null:C.map(x=>{const y=D.filter(y=>!r.some(t=>adj[t].includes(x)&&adj[t].includes(y)));if(y.length!==1)throw Error("miss");return D.indexOf(y[0])})));
let good=0;
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let l=j+1;l<5;l++)if(hits[i][j].every((v,a)=>hits[j][l][v]===hits[i][l][a]))good++;
seams[good]=(seams[good]||0)+1;
const k=parts(b)+" | "+parts(r);profiles[k]=(profiles[k]||0)+1;return}for(const w of adj[v])if(w>p[0]&&!p.includes(w))dfs([...p,w]);}
for(let v=0;v<50;v++)dfs([v]);
if(count!==1260||JSON.stringify(profiles)!=='{"5,5,5,5,5 | 5,5,5,5":1260}'||seams[10]!==1260)throw Error("pentagon replay");
```
