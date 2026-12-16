# A 27-cell Moore contact core cannot fill the clean rectangle

**Conditional, computer-assisted.** Suppose a degree-57 Moore graph contains an independent 397-set in the edge grid. If its negative-contact core has 27 cells, the intersection of its zero-defect rows and columns has at least one hole. This does not eliminate 27-cell cores with holes or establish nonexistence of the graph.

Use the [negative-contact reduction](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md). Its labels are `x = 8 − contacts`; the core consists of grid cells with `x = −1`. At size 27 there is no positive bank excess, so each bank has exactly five zero lines and the remaining head labels are 1. A cell with head labels `h,k` has core degree at least `4+h+k`, by `Bx = −4` at that cell. No two cells sharing a row or column can be joined by either a grid edge or a grid two-path: their head already supplies the unique two-path. The core also has girth at least five.

## Reduction to cycles with named attachments

Each clean line contains at least five core cells. It cannot contain six: those six vertices have pairwise disjoint closed neighborhoods in the core, each of size at least five. Thus if the clean 5×5 rectangle is full, both remaining cells lie off both clean axes. Call them a,b. Each has at least six neighbors, with at most five neighbors in the rectangle (at most one per row). They must be adjacent and have exactly five rectangle neighbors each, disjoint transversals A,B.

The radius-two ball about a contains exactly `1 + sum of d(w) over neighbors w of a` vertices, by girth. This is at least `1 + 6 + 5·4 = 27`. Thus the ball is the entire core, all five A vertices have degree four, and the same holds at b for B. Each of the 15 remaining rectangle vertices C has exactly one A-neighbor and one B-neighbor. Neither A nor B has internal edges (triangles), and there are no A–B edges (four-cycles using ab).

Each C vertex has at least two C-neighbors. To see it has at most two, its A and B neighbors differ in at least one coordinate. On that axis any C-neighbor must avoid the coordinates of the vertex and of both its A and B neighbors, three distinct values, by the edge and two-path rules. It can use at most one cell of each remaining coordinate. So C is a union of cycles of lengths at least five. Relabel A as the diagonal. The other transversal B is then defined by a derangement on five labels, up to simultaneous conjugation, of type 5 or 3+2.

## Exact replay

Search the residual cycles first, then attach each C vertex once to each transversal. Adding an edge must create neither a same-axis adjacency or two-path nor a triangle or four-cycle. A consecutive triple on a C cycle must have some available transversal vertex from each bank avoiding all three row and column labels; this is only a necessary pruning test. Each cycle starts at the first available cell and its reverse is skipped. The orderings of the lengths include every possibility for that convention.

Only two rows survive the cycle loop: type 5, lengths (10,5), with 1 packet; and type 3+2, length (15), with 12 packets. In each, every C vertex separately has both sorts of attachment available, but **no packet admits a joint assignment**. These counts are for the coded normalization, not claimed as isomorphism counts.

```js
function solve(pi,lengths){
const V=[[-1,6],[6,-1]], A=[], B=[], C=[];
for(let i=0;i<5;i++)for(let j=0;j<5;j++){let k=V.length;V.push([i,j]);if(j===i)A.push(k);else if(j===pi[i])B.push(k);else C.push(k);}
const adj=V.map(_=>new Set()), diff=(i,j)=>V[i][0]!==V[j][0]&&V[i][1]!==V[j][1];
function common(i,j){for(const k of adj[i])if(adj[j].has(k))return true;return false;}
function add(i,j){if(i===j||!diff(i,j)||adj[i].has(j)||common(i,j))return false;for(const w of adj[i])if(!diff(j,w)||common(j,w))return false;for(const w of adj[j])if(!diff(i,w)||common(i,w))return false;adj[i].add(j);adj[j].add(i);return true;}
function rem(i,j){adj[i].delete(j);adj[j].delete(i);}
for(let i=0;i<5;i++)if(!add(0,A[i])||!add(1,B[i]))throw Error("wing");if(!add(0,1))throw Error("center");
const T=Array.from({length:27},()=>Array.from({length:27},()=>new Uint8Array(27)));
for(const x of C)for(const y of C)for(const z of C){
 T[x][y][z]=+(diff(x,y)&&diff(y,z)&&diff(z,x)&&[A,B].every(U=>U.some(a=>diff(a,x)&&diff(a,y)&&diff(a,z))));
}
let calls=0,loops=0,ports=0,solutions=0,found=null;
function complete(){
 loops++;const op=C.map(v=>[A.filter(a=>add(a,v)&&(rem(a,v),true)),B.filter(b=>add(b,v)&&(rem(b,v),true))]);
 if(op.some(q=>q.some(x=>!x.length)))return;ports++;
 const order=Array.from({length:15},(_,i)=>i).sort((a,b)=>op[a][0].length*op[a][1].length-op[b][0].length*op[b][1].length);
 function go(k){if(k===15){solutions++;found=adj.map(x=>[...x]);return;}const i=order[k],v=C[i];for(const a of op[i][0])if(adj[a].size<4&&add(a,v)){for(const b of op[i][1])if(adj[b].size<4&&add(b,v)){go(k+1);rem(b,v);if(found)break;}rem(a,v);if(found)break;}}
 go(0);
}
function grow(k,ps,left){if(found)return;calls++;
 const n=ps.length, x=ps[n-1], s=ps[0];
 if(n===lengths[k]){
   if(ps[1]>x||!T[ps[n-2]][x][s]||!T[x][s][ps[1]]||!add(x,s))return;
   if(k+1===lengths.length)complete();else grow(k+1,[left[0]],left.slice(1));
   rem(x,s);return;
 }
 for(const y of left)if((n<2||T[ps[n-2]][x][y])&&add(x,y)){grow(k,[...ps,y],left.filter(z=>z!==y));rem(x,y);if(found)break;}
}
grow(0,[C[0]],C.slice(1));return {pi,lengths,calls,loops,ports,solutions,found};
}

const perms = [[1,2,3,4,0],[1,2,0,4,3]];
const partitions = [[15],[5,10],[10,5],[6,9],[9,6],[7,8],[8,7],[5,5,5]];
const ret = perms.flatMap(p => partitions.map(l => solve(p,l)));
if (ret.some(r=>r.solutions) ||
    ret.map(r=>r.loops).join() !== "0,0,1,0,0,0,0,0,12,0,0,0,0,0,0,0" ||
    ret.some(r=>r.loops!==r.ports)) throw Error("certificate mismatch");
console.table(ret.map(({found,...r})=>r));
```

Next: a single hole gives one row wing, one column wing and one doubly dirty cell. Two holes give two wings on each axis and no doubly dirty cell. Neither geometry has the radius-ball argument above in this form.
