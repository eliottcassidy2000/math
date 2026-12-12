# Every 225-red nine-phase optimum needs all 81 labels in an affine triangle-free target

The [225-red phase inventory](https://github.com/eliottcassidy2000/math/blob/3fde41a7f45c1bebf3b2983bf4e2cc68d4899d5c/05-knowledge/results/fermat_erdos151_connected_ternary_225_red_optima_all_directions_joint_20261212.md) lists 216 labeled optimal palettes, and [the affine orbit calculation](./euler_erdos151_optimal_225_palette_cycles_and_phase_hamming_geometry_20261212.md) puts them in exactly two orbits, with two tags and three tags respectively. This is a sharp obstruction for a **fixed palette**: an affine vertex-label map from the 81 vertices to a triangle-free graph, even allowing a deletion mask on candidate edges, cannot identify any two vertices of any of the 216 optima. The unrestricted label maps in [Hadamard's obstruction](https://github.com/eliottcassidy2000/math/blob/f9aea88f859ee3a652044e76806a20207b372a0d/05-knowledge/results/hadamard_erdos151_225_red_trianglefree_label_obstruction_20261212.md) are a different model because they need not be affine.

## Exact obstruction

For each red graph R, an allowed target must contain every edge in the image of R. It can neither contain a loop nor contain a triangle. Optional deletions can veto extra *physical* edges, but cannot remove a target edge required by some red edge. Any noninjective affine map has a kernel containing a projective line B. If the B-quotient already makes a loop or a triangle, every coarser quotient remains impossible: its images either stay distinct and still form a triangle or identify adjacent vertices and make a loop. Thus it suffices to check the 40 one-dimensional projective kernels, not every partition of the 81 labels.

There are eight selected step directions, all appearing in red edges (each pure line is covered); their kernels make loops. The remaining 32 have loopless images on 27 vertices. In the two-tag orbit every one of these 32 targets contains a triangle, and the smallest number of such triangles is **12** (attained twice). In the three-tag orbit the smallest is **6** (attained once). These counts concern triangles in the *red image* and are distinct from Shannon's ghost count for a separately optimized nine-label selector. Neither palette orbit can even reach a triangle-free 27-label affine target, though relaxing the palette achieves 27 on this board. The identity map to its original red graph gives a sharp 81-label upper bound for this fixed-palette problem.

## Exact 32-kernel verifier

Coordinates and edge starts are those in the original step list. By affine invariance it is enough to use one fixed palette word in each orbit. This replay verifies their 225 edges and checks all loops and triangles in the images without randomized search.

```js
const S=[1,3,4,9,10,27,30,37],N=81,V=Array.from({length:N},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),
 id=x=>x.reduce((s,c,i)=>s+c*3**i,0), A=V.map(x=>V.map(y=>id(x.map((c,i)=>(c+y[i])%3)))),neg=V.map(x=>id(x.map(c=>(3-c)%3))),
 dot=(x,y)=>V[x].reduce((s,c,i)=>s+c*V[y][i],0)%3, P=V.flatMap((v,i)=>v.find(c=>c)===1?[i]:[]);
const samples=[
 [4,37,"101000100101001100000110010101000010010011000000011100110000010100100001"],
 [4,47,"101000001100001001000110100110000001100010110100000011010110000011001000"]
];
for(const [a,b,w] of samples){
 const q0=V.map((_,x)=>dot(a,x)+3*dot(b,x)),red=[];
 for(let i=0;i<S.length;i++)for(let x=0;x<N;x++)if(w[9*i+q0[x]]==='1')red.push([x,A[x][S[i]]]);
 if(red.length!==225)throw Error("red count");const hist={},minK=[];let loops=0,best=Infinity;
 for(const k of P){
  const re=V.map((_,x)=>Math.min(x,A[x][k],A[x][neg[k]])),L=[...new Set(re)],q=re.map(x=>L.indexOf(x));
  if(red.some(([x,y])=>q[x]===q[y])){loops++;continue;}
  const B=Array.from({length:27},()=>Array(27).fill(false));
  for(const [x,y] of red)B[q[x]][q[y]]=B[q[y]][q[x]]=true;
  let t=0;for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)if(B[a][b])
   for(let c=b+1;c<27;c++)if(B[a][c]&&B[b][c])t++;
  hist[t]=(hist[t]??0)+1;if(t<=best){if(t<best)minK.length=0;best=t;minK.push(k);}
 }
 if(loops!==8||best!==(b===37?12:6)||minK.length!==(b===37?2:1))throw Error([a,b,hist,loops,minK]);
 console.log([a,b,hist,loops,minK]);
}
```
