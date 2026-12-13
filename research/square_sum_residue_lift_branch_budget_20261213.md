# Exact joint branch budget for square-sum residue lifts

**Atlas intake.** The [square-sum residue seam](https://github.com/eliottcassidy2000/abstract-structures/blob/347e76e5b919211c68d5231fb5ad14a6c86fe042/abstract-concepts/two-square-contacts-and-singular-residue-seams.md) supplies the mixed-depth reduction for nonzero root marks, and the [two-contact unit-window card](https://github.com/eliottcassidy2000/abstract-structures/blob/0e406fb10ebcc63e8f278f9db44dfe4d601e1ba8/concepts/square-sum-endpoints/singular-square-contact-lift-budget.md) asks how many lifts, not just whether a lift exists. The [graceful four-port obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/b2c3f4c8e621d600f67596e58eaf58402299c4f0/abstract-concepts/graceful-completion-four-boundary-ports-rado-obstruction.md) warns that singleton passes do not control the joint budget. Here the joint count is exact, with one extra digit of survival at 2.

## Theorem

Given a finite simple graph on a fixed vertex set, impose
```
y_u + y_v = b_e (mod p^d_e),     e=uv,   0 <= d_e <= H.
```
For j=1,...,H let G_j keep just the edges with d_e >= j and keep all vertices. Let c_j be its number of components. If the mixed system is consistent, then there are exactly p^B solutions modulo p^H, where:
* For odd p, B is the sum over j of the number of bipartite components of G_j. Isolated vertices count.
* For p=2, B is the sum over j of c_j minus the number of G_j components containing a nonbipartite component of G_(j+1). Take G_(H+1) to have no edges.

This also gives normalized p-adic measure p^(B-H|V|). It covers *all* solutions for the vertex coordinates, not the number of compatible root tuples. For any H' >= H the count multiplies by p^((H'-H)|V|).

## Proof

An occupied fiber of a homomorphism is a translate of the kernel, so set all b_e to zero. Choose a spanning forest by running Kruskal in decreasing depth, ignoring depth-zero edges. Give vertices signs by alternating along this forest, and write y_v = sign(v) z_v. At each level j the forest edges of depth at least j span the components of G_j. The tree equations say that the jth base-p digit of z is constant on each G_j component, with digits numbered from 1 at the least significant position. Conversely, independent choices of these component digits give precisely the solutions of all tree equations.

An extra edge of depth d with opposite signs adds nothing, since its ends are connected by a tree path of depth at least d. An extra edge with equal signs imposes 2z_u=0 mod p^d; the tree already makes z_v=z_u mod p^d. At an odd prime this kills the digits through d; at 2 it kills only the digits through d-1. A component of G_j has an equal-sign edge of depth at least j exactly when it is nonbipartite: the threshold forest already gives its only bipartition up to reversing signs. Thus at 2 it is the odd components one level *higher* that force the current digit to zero, and several such descendants force it only once if they have the same containing component. Each remaining digit contributes a factor p. This proves both formulas.

## A graph of actual square marks where all separate levels pass but the joint test fails

Use two disjoint triangles and join one vertex of each by a path of length two. Give the six triangle vertices label mark 2 mod 16 and the interior path vertex mark 7 mod 16. Give all triangle edges root mark 2 except one edge of the second triangle, which gets 6. Give both path edges root mark 3. These all pass the initial square-sum congruence. Write the vertex labels as the marked representatives plus 16y.

The squares of all roots congruent to 2 mod 16 fill 4 mod 64, and those congruent to 6 fill 36 mod 64. The squares of roots congruent to 3 fill 9 mod 32. Thus the triangles give depth-two equations on y with right sides (0,0,0) and (0,0,2) respectively; the path gives depth-one equations with both right sides zero. Mod 2 the entire graph admits y=0. At level two alone (discarding the path), each triangle admits a solution mod 4: all zeros on the first, and 1,1,3 on the second, with 1 on both endpoints of its exceptional edge. But each triangle forces the same parity everywhere within itself, even for the first and odd for the second. The path forces the parities at its ends to agree. So the mixed graph has no lift. Compare to a single depth-two odd cycle, where the extra final free bit exists precisely because 2y=0 mod 4 allows both 0 and 2.

## Consequence for nonzero root marks

When every root mark s_e is nonzero mod p^k, its square fills one coset of depth D_e: k+v_p(s_e) for odd p and 2v_2(s_e)+max(3,k-v_2(s_e)+1) at 2. Apply the theorem after checking the initial squares mod p^k, taking b_e=(s_e^2-r_u-r_v)/p^k and d_e=D_e-k for vertex marks r_v. The exact measure is conditional on consistency; the example shows why testing each threshold separately cannot establish it. Zero root marks are not single cosets and are outside this reduction. No rational or positive-integer feasibility is asserted.

## Replay

Exhaust all depth patterns on six possible edges of K4 for (p,H)=(2,3),(3,2),(5,1), and count label vectors directly. The numbers of depth patterns are 4096, 729, and 64. This replay independently checks the homogeneous counting formula; the inhomogeneous conclusion and arbitrarily large graphs follow from the proof.

```js
function blocks(n,edges,k){
 const comp=Array(n).fill(-1),color=Array(n).fill(-1),odd=[];
 for(let s=0;s<n;s++)if(comp[s]<0){
  comp[s]=s;color[s]=0; const q=[s];odd[s]=false;
  for(let i=0;i<q.length;i++)for(const [a,b,d] of edges)if(d>=k){
   const v=q[i],w=a===v?b:b===v?a:-1;if(w<0)continue;
   if(comp[w]<0){comp[w]=s;color[w]=color[v]^1;q.push(w);}
   else if(color[w]===color[v])odd[s]=true;
  }
 }
 return {comp,odd};
}
function dim(p,n,e,h){
 let sum=0;
 for(let j=1;j<=h;j++){
  const g=blocks(n,e,j), f=blocks(n,e,j+(p===2?1:0));
  sum+=new Set(g.comp).size-new Set(f.odd.flatMap((v,i)=>v?[g.comp[i]]:[])).size;
 }
 return sum;
}
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
for (const [p,h] of [[2,3],[3,2],[5,1]]) {
  const N=p**h, M=(h+1)**6;
  for(let mask=0;mask<M;mask++){
    let m=mask;
    const e=E.map(([u,v])=>{
      const d=m%(h+1);m=Math.floor(m/(h+1));return [u,v,d,p**d];
    });
    let count=0;
    for(let x=0;x<N;x++)for(let y=0;y<N;y++)
    for(let z=0;z<N;z++)for(let w=0;w<N;w++){
      const a=[x,y,z,w];
      if(e.every(([u,v,d,q])=>(a[u]+a[v])%q===0))count++;
    }
    if(count!==p**dim(p,4,e,h))throw Error([p,h,mask,count]);
  }
  console.log(p,h,M);
}
```
