# The literal radius chord: two square-sum slices force distant stitches

Use the original right-angle picture, with O=(0,0), radius tips U=(R,0), V=(0,R), and the inset rectangle's opposite vertex (x,y) on the arc. The marked interior diagonal b of that rectangle is R because the *other* diagonal joins O to (x,y). The outer chord d=UV has length sqrt(2)R and equation X+Y=R. Its quarter-disk cap is not the octant chord from (R,0) to (floor(R/sqrt(2)),floor(R/sqrt(2))) used in the [first cap note](./first-25-chord-cap-square-sum-signed-collatz-density.md). The two differ even when reflected into a common octant.

For integer R the closed quarter-disk cap X+Y≥R has exactly

    (D(R)+3)/4 − R(R−1)/2

lattice points, where D(R) counts the full disk including its axes. Indeed the closed quarter disk has (D(R)−1)/4+R+1 lattice points, and exactly R(R+1)/2 nonnegative lattice points satisfy X+Y<R (all automatically in the disk). Thus the true Gauss discrepancy is exactly four times this cap count after subtracting the displayed elementary terms and the quarter-area. A square-sum graph samples these diagonal slices at square values of X+Y only. Even before imposing a disk radius cutoff on edges, literal adjacency has a rigidity that total lattice counts cannot see.

## Exact two-slice decomposition on [n]

Let k≥3 and k²≤n+1≤(k+1)². Put a=k², b=(k+1)², h=b−a=2k+1. Keep only the edges x+y=a or x+y=b on the vertex set [n]. This is a disjoint union of **k+1 paths** (allowing an isolated vertex as a trivial path). Its components are exactly the residue orbits

    r ~ a−r mod h.

Each layer is a matching. An alternating walk of two steps translates the integer by h or −h; hence a graph cycle cannot close. Counting edges with no self loops gives floor((a−1)/2) in the lower layer and n−floor(b/2) in the upper. Their sum is n−k−1, so the forest has k+1 components. An exact endpoint case n=k²−1 or n=(k+1)²−1 is allowed. Every residue modulo h occurs because n≥h, the involution has one fixed residue (h odd), and edges stay in one residue orbit; the component count therefore proves that each whole orbit is connected. Even-length transport remembers the signed translation, but *stitching* these components also requires the physical path ports, not just the orbit labels.

A Hamiltonian path in the full square-sum graph must use at least k edges outside these two slices. If it uses exactly k, it retains all two-slice edges. The following criterion is both necessary and sufficient for equality: order the k+1 component paths and orient each one, then require that the last vertex of each and the first of the next sum to an outside square. The physical endpoint marks enforce compatibility at both ends; a Hamilton path in a port-forgetting quotient alone is not sufficient.

## Long jumps are forced at the lower end

Now let n=k²−1 with k≥5. The two-slice graph has two ports per component and no isolated vertices. Its full list of degree-one vertices consists of 1 through h and **one** additional port above h, at half of whichever of a,b is even. All vertices below a have a lower-layer partner except the even-layer self-loop, and the upper layer is undefined precisely on 1 through h (plus its own self-loop if even). The even-square midpoint is above h and lies in [n]. Thus for an optimal k-stitch path at least k−1 of the stitches have both ends ≤h and each has sum ≤2h−1=4k+1. They sit far below the literal outer chord X+Y=n.

There is also an exact budget statement for paths using k+j stitches, j≥0. They omit exactly j original two-slice edges. Every stitch having an endpoint above h must consume one of at most 2j+1 available incidences there: the unique old high port plus the two incidences from each omitted edge. Consequently at least max(0,k−j−1) stitches still lie on the small board [h]. Extra local edits can avoid some long jumps, but each such edit saves at most one of the required small-board stitches in this bound. This is a path constraint on the actual integer labels, not a Gauss-discrepancy estimate or a proof of the [Chan–Pak path-count conjecture for tournaments](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Exact finite tests

A memoized search on the marked port states, not on all n vertices, finds an optimal k-stitch path at n=k²−1 for k=6 through 28. The search at k=5 exhausts its states and finds no optimal path. At k=6 (n=35), take the directed stitches

    1→8, 2→7, 3→13, 10→6, 4→12, 11→5.

Between stitches follow the corresponding whole two-layer components; the endpoints of the full path are 9 and 18. The stitch counts at other values are finite evidence, not an infinite construction. Optional exact replay below prints witnesses and distinguishes exhausting the state set from hitting the search cap.

Archive inputs: [Gauss's square-label transport and hidden cycle cut](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md) motivates keeping the ports; [Euler's carry-Hall height constraint](https://github.com/eliottcassidy2000/math/blob/bdea59ad26b9c4a5bcf914eca638f7ee4d8b0a8b/research/square-sum-carry-hall-height-27-over-32.md) explains why residue information alone is weaker than marked height; the [reciprocal integral bank](./exponential-integral-laurent-dihedral-fiber-rank.md) provides a distinct case where two reflections and an ordered mark should not be replaced by a single undirected report. The [signed Collatz cap law](./first-25-chord-cap-square-sum-signed-collatz-density.md) prices single Collatz steps on the endpoint plane; the present result prices the different operation of stitching whole square-sum components.

```js
function solve(k, cap=5e5) {
 const a=k*k,n=a-1,h=2*k+1,b=a+h;
 const adj=Array.from({length:n+1},(_,i)=>i? [a-i,b-i].filter(j=>j>0&&j<=n&&j!==i):[]);
 let paths=[], seen=new Set();
 for (let i=1;i<=n;i++)if(adj[i].length<2&&!seen.has(i)){
  let v=i,p=0;
  while(v){seen.add(v);let w=adj[v].find(z=>z!==p)||0;p=v;v=w;}
  paths.push([i,p]);
 }
 let indexes={}; paths.forEach(([u,v],i)=>{(indexes[u]??=[]).push([i,v]);if(u!==v)(indexes[v]??=[]).push([i,u])});
 let next={};for(const u0 in indexes){const u=Number(u0), opts=next[u]=[];
 for(let j=Math.floor(Math.sqrt(u))+1;j*j<=2*n;j++){
  let v=j*j-u;if(v>n||v===u||j*j===a||j*j===b)continue;
  if(indexes[v])for(const [p,exit] of indexes[v])opts.push([p,exit,v]);
 }}
 let call=0,seenStates=new Set(),trail=[];
 const dfs=(mask,u,left)=>{
   if(!left)return true;
   if(++call>cap)return false;let key=mask.toString()+':'+u;if(seenStates.has(key))return false;
   let choices=(next[u]??[]).filter(([i])=>!(mask&(1n<<BigInt(i))));
   choices.sort((a,b)=>next[a[1]].length-next[b[1]].length);
   for(const [i,exit,v] of choices){trail.push([u,v]);if(dfs(mask|(1n<<BigInt(i)),exit,left-1))return true;trail.pop();if(call>cap)break;}
   seenStates.add(key);return false;
 };
 let ok=false;
 outer:for(let i=0;i<paths.length;i++)for(const u of paths[i]){
  if(dfs(1n<<BigInt(i),u,paths.length-1)){ok=true;break outer;}
  if(call>cap) break outer;
 }
 return {k,ok,call,trail,nontrivial:paths.filter(([u,v])=>u>h||v>h)};
}
for(let k=5;k<=28;k++) {
 const r=solve(k,30000);
 if(k===5 ? (r.ok||r.call>30000) : !r.ok) throw Error(JSON.stringify(r));
 console.log(r);
}
```
