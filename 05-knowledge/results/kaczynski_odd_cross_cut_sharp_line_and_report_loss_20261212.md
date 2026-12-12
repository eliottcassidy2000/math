# The sharp line-plus-report loss budget for every odd cross-cut

**Theorem.** For every odd m,n>=3, a fixed bank of exactly ceil(3mn/2) distinct opposite-observer quartet comparisons recovers all relative bits after deletion of any one row or column followed by loss of any one remaining comparison. This completes the odd-by-odd case of [Gauss's even-side theorem](gauss_opposite_observer_line_plus_report_loss_even_rectangles_20261212.md).

The measurement graph uses one vertex per cell; a legal quartet reports a difference on two cells in a common row or column. Connectivity after the two failures is necessary and sufficient: read differences along a spanning tree to recover the cell labels up to a common additive constant. Every vertex must have degree at least three. If a degree-one or degree-two vertex has a neighbor, delete the line through that particular neighbor not containing the vertex, then erase the remaining edge if necessary. The vertex is isolated with other survivors. Degree zero already fails. This proves the lower bound and works even with repeated queries. The construction below uses only distinct comparisons.

## A construction when n is odd and n>=7

Write row labels as Z/m. In each row put a cycle through the n columns. Use three types A,B,C of columns, whose unmatched row labels are a=0,1,(m+1)/2 respectively. In a column of type a, add all pairs x -- (2a-x) on rows other than the fixed point a.

Any two distinct matching types give a spanning path on all the rows. To see this, first adjoin a temporary row infinity and pair it with the unmatched vertex of each matching. The two full matchings have distinct edges. A component of their union not containing infinity would be closed under translation by 2(a-b), which is a unit mod m for each of the three pairs: the possible differences are 1,(m+1)/2,(m-1)/2 up to sign. Such a component would contain every finite row, an impossibility. Hence the union of the full matchings is a single cycle, and removing infinity gives the spanning path. The three incomplete matchings together contain a **spanning cycle**: the third matching contains edge 0 -- 1, closing the spanning path supplied by the first two.

Choose a cyclic column word with each type appearing at least twice, no two consecutive types equal, and exactly one type of odd multiplicity. An explicit choice starts with (ABC)^(2t), where t=floor(n/6). At n=6t+1 insert an A between the first B and C. At n=6t+3 append BAB. At n=6t+5 append BABAC. These words satisfy the conditions including across the cyclic boundary.

In the unmatched row for each type, pair its same-type columns disjointly and add one chord per pair. They are nonadjacent in the column cycle. There is precisely one unmatched cell left. Give it one additional chord to a nonadjacent column of a different type in its row. Such a column exists: the two other types occupy at least four columns, and at most two are its neighbors. This makes all degrees three except the endpoint of that last chord, which has degree four. In particular the count is ceil(3mn/2).

## Why both faults are tolerated

* **Row loss:** each remaining row is connected internally even after a horizontal edge erasure. If a vertical comparison is erased, a second column of the same type supplies any lost vertical adjacency on the quotient of rows. Thus all three matching types remain on that quotient, with the lost row removed. The spanning cycle with one vertex removed connects the remaining rows.
* **Column loss, then vertical comparison or chord:** each row still contains the spanning horizontal path in its surviving columns. All three types survive the column loss, and at least two complete types survive even if a vertical comparison is erased. The spanning path of those two types connects all row paths. If a chord is erased instead there is no vertical damage.
* **Column loss, then an edge of a row path:** only that row can split. The other rows remain connected together, by the three-type spanning cycle with the split row removed. A fragment with at least two cells contains adjacent columns of distinct types, so at least one cell has a vertical comparison out of its row. A singleton either has one too, or has a reserved chord. In a path obtained by deleting a column, a singleton caused by erasing one path edge is necessarily an endpoint, so the lost column was one of its two original cycle neighbors. By construction its reserved chord goes to a nonneighbor and survives, joining the singleton to the other fragment. This covers all faults.

Transpose if needed. Odd shapes not yet covered have both sides in {3,5}. On each such board start with the toroidal row and column cycles. First index all horizontal edges in row-major cell order (edge from (i,j) to (i,j+1 mod n)), then all vertical edges in row-major order (edge from (i,j) to (i+1 mod m,j)). The following zero-based deletion masks leave exactly ceil(3mn/2) edges:
 
| Shape | Deleted indices | Literal line-and-edge deletion checks |
|---|---|---:|
| 3 x 3 | 1,6,9,14 | 42 |
| 3 x 5 | 3,11,16,17,20,23,24 | 115 |
| 5 x 5 | 1,6,11,13,17,22,28,29,35,41,44,45 | 266 |

Here is a replay. It checks connectivity plus absence of bridges after line loss, equivalent to testing every subsequent edge deletion. The 120 larger odd cases cover 1,310,700 line-and-edge pairs, in addition to 423 small cases. This is a finite robustness theorem for gluing fixed coordinate differences; it makes no claim about height or descent on Spec(Z).

```js
function edges(m,n){let E=[];for(let i=0;i<m;i++)for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);for(let i=0;i<m;i++)for(let j=0;j<n;j++)E.push([i*n+j,((i+1)%m)*n+j]);return E}
function check(m,n,E,whole=false){
let hits=0;
for(let t=0;t<m+n;t++){
 const active=x=>t<m?(x/n|0)!==t:x%n!==t-m;const S=Array.from({length:m*n},()=>[]);E.forEach(([a,b],i)=>{if(active(a)&&active(b)){S[a].push([b,i]);S[b].push([a,i]);hits++}});
 const seen=[],low=[];let time=0,bridge=false;
 function dfs(v,p){seen[v]=low[v]=++time;for(const [w,id] of S[v])if(id!==p){if(!seen[w]){dfs(w,id);if(low[w]>seen[v])bridge=true;low[v]=Math.min(low[v],low[w])}else low[v]=Math.min(low[v],seen[w]);}}
 dfs(S.findIndex((_,i)=>active(i)),-1);if(time!==m*n-(t<m?n:m)||bridge)return 0;
}
return hits;
}
function construct(m,n){
 const E=[],T=[];
 const t=Math.floor(n/6);for(let j=0;j<2*t;j++)T.push(0,1,2);
 if(n%6===1)T.splice(2,0,0);
 if(n%6===3)T.push(1,0,1);
 if(n%6===5)T.push(1,0,1,0,2);
 for(let i=0;i<m;i++)for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);
 const mark=[0,1,(m+1)/2];const bank=[[],[],[]];
 for(let j=0;j<n;j++){
  const c=T[j],a=mark[c];bank[c].push(j);
  for(let x=0;x<m;x++){const y=(2*a-x+m)%m;if(x<y)E.push([x*n+j,y*n+j]);}
 }
 for(let c=0;c<3;c++){
  const a=mark[c],J=bank[c];
  for(let j=0;j+1<J.length;j+=2)E.push([a*n+J[j],a*n+J[j+1]]);
  if(J.length%2){const x=J.at(-1),y=T.findIndex((k,j)=>k!==c&&j!==x&&(j+1)%n!==x&&(x+1)%n!==j);if(y<0)throw Error("no chord");E.push([a*n+x,a*n+y])}
 }
 if(E.length!==Math.ceil(3*m*n/2)||new Set(E.map(x=>x.slice().sort((a,b)=>a-b).join())).size!==E.length)throw Error("budget");
 return E;
}
let a=0,b=0;for(let m=3;m<=25;m+=2)for(let n=7;n<=25;n+=2){let c=check(m,n,construct(m,n));if(!c)throw Error([m,n]);a++;b+=c}console.log({boards:a,checks:b});
for(const [m,n,D] of [[3,3,[1,6,9,14]],[3,5,[3,11,16,17,20,23,24]],[5,5,[1,6,11,13,17,22,28,29,35,41,44,45]]]){
 const E=edges(m,n).filter((_,i)=>!D.includes(i));
 if(E.length!==Math.ceil(3*m*n/2)||!check(m,n,E))throw Error([m,n]);
 console.log([m,n,check(m,n,E)]);
}

```
