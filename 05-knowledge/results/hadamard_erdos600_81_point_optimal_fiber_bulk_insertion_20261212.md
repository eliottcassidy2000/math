# Optimal nine-fiber insertion and seven interchangeable masks at cap 6r

[Littlewood's cycle repair](https://github.com/eliottcassidy2000/math/commit/54f46f80ed0392cab2a1c0065dfb653cbcf524f1) inserts 81 edges into the 810-edge Brouwer–Haemers base board at its [sharp six-page barrier](https://github.com/eliottcassidy2000/math/commit/ecd2300c08300be5846180c22df2f23a2eadb93b). Replacing each cycle by a suitable K₄,₅ raises this to **180/810=2/9 of the old edges**, with no deletions. This is optimal among insertions confined to those nine fibers. It gives the same gain in every tensor dimension and under every r-fold independent blowup.

Split the board by the initial two coordinates in F₃⁴. Each nine-point fiber is independent. Label its last two coordinates by i=x₃+3x₄. Put a complete bipartite graph inside each fiber, using mask 15, that is {0,1,2,3} versus {4,5,6,7,8}. Every new edge had six old common neighbors. It gains none: within its fiber old edges are absent and the inserted graph is triangle-free; outside its fiber no new incidence from its endpoints is possible.

For old edges between fibers, let t be the number of differing tail coordinates. That count is 0,1,or 2, and the first-coordinate difference fixes it by Q=0. Let H_M be the bipartite insertion mask M and tag(i,j) the number of differing tail coordinates. For endpoints i,j with tag(i,j)=t in fibers using masks M,N, the number of extra pages is exactly
```
C(M,N;i,j) = Σ_z H_M(i,z) 1_tag(z,j)=t + Σ_z H_N(j,z) 1_tag(i,z)=t.
```
Both-new common neighbors are impossible because the endpoints lie in different fibers. The short exact check below gives C≤5, so old books stay within six. Within the original 81-point board, the old-book histogram after uniform mask 15 is 162,36,90,270,126,126 at sizes 1 through 6; all 180 inserted edges have six pages. Any feasible insertion restricted to a fiber must be triangle-free, because each inserted edge is already saturated by six old pages. Mantel's bound on nine vertices is 20, attained by K₄,₅. For the categorical product replace only one factor by the expanded graph, leaving all other factors unchanged; other-factor codegrees on edges equal one, and the relative edge gain is unchanged. Twin blowup multiplies the books by r and both edge counts by r².

## Independent mask choices without spending any more pages

There is a bank of **seven** distinct four-subsets, represented by masks
```
77, 312, 197, 452, 201, 306, 305.
```
Every pair of masks from this bank passes the old-page test for every possible tail tag (including two equal masks). Thus each of the nine fibers can independently choose any of the seven, giving 7⁹ labelled repairs with the same maximal insertion count. This is an exact maximum for a bank whose members must be pairwise compatible in *every* tail tag. The exhaustive code below checks all 126 four-subsets, finds 108 that are self-compatible and certifies maximum clique seven in the corresponding universal compatibility graph. This last optimality does not bound schedules whose masks depend on the specific contact tags of their fibers.

```js
const tag=(i,j)=>Number(i%3!==j%3)+Number(Math.floor(i/3)!==Math.floor(j/3));
const H=(m,i,j)=>((m>>i)^(m>>j))&1;
function ok(m,n){
 for(let i=0;i<9;i++)for(let j=0;j<9;j++){
  let c=0,t=tag(i,j);
  for(let z=0;z<9;z++)c+=Number(H(m,i,z)&&tag(z,j)===t)+Number(H(n,j,z)&&tag(i,z)===t);
  if(c>5)return false;
 }
 return true;
}
const bank=[77,312,197,452,201,306,305];
if(!ok(15,15)||!bank.every(m=>bank.every(n=>ok(m,n))))throw Error("bank");
const masks=Array.from({length:512},(_,i)=>i).filter(m=>m.toString(2).replaceAll("0","").length===4&&ok(m,m));
const a=masks.map(m=>masks.map(n=>m!==n&&ok(m,n)));
let best=0;
function expand(size,C){
 if(!C.length){best=Math.max(best,size);return;}
 const U=C.slice(),order=[],bounds=[];let col=0;
 while(U.length){
  col++;let avail=U.slice();
  while(avail.length){
   const v=avail.pop();order.push(v);bounds.push(col);
   U.splice(U.indexOf(v),1);avail=avail.filter(w=>!a[v][w]);
  }
 }
 const left=order.slice();
 for(let i=order.length-1;i>=0;i--){
  if(size+bounds[i]<=best)return;
  const v=left.pop();expand(size+1,left.filter(w=>a[v][w]));
 }
}
expand(0,masks.map((_,i)=>i));
if(masks.length!==108||best!==7)throw Error([masks.length,best]);
```
