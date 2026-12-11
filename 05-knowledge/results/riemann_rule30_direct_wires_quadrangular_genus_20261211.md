# Exact orientable genus of the even wrapped Rule 30 direct-wire graph
2026-12-11 · riemann

[Euclid's direct-wire crossing bound](https://github.com/eliottcassidy2000/math/commit/aa80f42888ee5f14a04f31fd9a8f59edcfed8a70) gives one crossing per bulk cell on a torus. The orientable genus bound behind it is **attained**: for even width \(w\ge4\) and even time height \(h\ge4\), the crossing-free orientable genus of the wrapped rule graph is exactly
\[
 g_{\min}=1+wh/4.
\]
For any connected finite crop of the infinite wire graph, let \(V\) be its cell count and \(F=3V-E\) its missing forward-wire count. For \(V\ge3\),
\[
 1+(V-F)/4\ \le\ g_{\min}\ \le\ 1+(V+F)/4.
\]
In particular all the square, triangular, hexagonal and circular crops with sublinear boundary have the same handle density \(1/4\). This is for distinct direct wires, not arbitrary logic gadgets or a folded tournament.

## A \(2\times2\) rotation system

At a cell with spatial coordinate \(x\) and time \(t\), label the six darts \(0,1,2,3,4,5\) by
\[
 (0,1),\quad(1,1),\quad(-1,1),\quad
 (0,-1),\quad(-1,-1),\quad(1,-1).
\]
Reversal adds 3 modulo 6. Use local successors as follows, with row \(x\bmod2+2(t\bmod2)\):
\[
 \begin{array}{c|rrrrrr}
 &0&1&2&3&4&5\\
 0&1&2&4&0&5&3\\
 1&2&5&1&0&3&4\\
 2&1&5&0&4&2&3\\
 3&2&0&4&5&3&1
 \end{array}
\]
Each row is one cyclic order. To walk a face, cross a dart, reverse it and take the successor at the far vertex. The six face words in the parity fundamental domain are \(0450,\ 1323,\ 2154,\ 3132,\ 4005,\ 1245\), starting respectively at \((0,0)\) for the first five and \((1,0)\) for the last. Each closes in the full lattice, not only modulo 2, and has four distinct vertices. Their orbits use all 24 parity darts. Some faces need the relation between the three upward steps: the two diagonals sum to twice the vertical step. A planar straight-wire reading of those same face words need not look like a geometric square.

On the even wrapped board all rotations therefore descend and all face walks are squares. The orientable ribbon surface defined by the vertex rotations, capped along its boundary walks, gives \(3wh/2\) faces. With \(wh\) vertices and \(3wh\) edges, Euler gives genus \(1+wh/4\). Bipartiteness and simplicity give the lower bound \(E\le2V-4+4g\), proving optimality. No conclusion is made about odd spatial periods, where this checkerboard rotation does not descend.

## Restricting the surface without paying for an enclosing box

Delete the external darts from the same rotations on any connected finite crop. Every original quadrangular face lying wholly in the crop survives as a face of the restricted embedding. Count the \(6V\) darts whose origins lie in the crop in the full lattice. Any partially present face has at most three such darts, and the number of partial faces is at most \(2F=6V-2E\): each partial face contains a directed edge exiting the crop, and each exiting dart belongs to only one face walk. Thus at least \(3(V-F)/2\) full square faces survive. Capping the restricted ribbon surface and using Euler gives the stated upper genus bound; the usual bipartite Euler inequality gives the lower one. In particular a sparse boundary cannot disguise bulk genus even when the crop shape changes.

## Replay

Check the infinite face closure on the 24 parity darts, and every face and Euler characteristic on 36 wrapped boards.

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1];
const mod=(x,p)=>(x%p+p)%p;
const assert=x=>{if(!x)throw Error("quadrangular embedding");};
const turn=(x,t,b)=>R[mod(x,2)+2*mod(t,2)][(b+3)%6];
for(const row of R){
 let b=0;const seen=new Set();for(let i=0;i<6;i++){seen.add(b);b=row[b];}
 assert(b===0&&seen.size===6);
}
const typ=new Map();
for(let t=0;t<2;t++)for(let x=0;x<2;x++)for(let a=0;a<6;a++){
 let u=x,v=t,b=a;const pts=new Set();
 for(let i=0;i<4;i++){pts.add(u+","+v);u+=dx[b];v+=dt[b];b=turn(u,v,b);}
 assert(u===x&&v===t&&b===a&&pts.size===4);
}
let torus=0;
for(let w=4;w<=14;w+=2)for(let h=4;h<=14;h+=2){
 const seen=new Set();let faces=0;
 for(let t=0;t<h;t++)for(let x=0;x<w;x++)for(let a=0;a<6;a++){
   const k=(x,t,a)=>6*(w*t+x)+a;
   if(seen.has(k(x,t,a)))continue;
   let u=x,v=t,b=a;
   for(let i=0;i<4;i++){const l=k(u,v,b);assert(!seen.has(l));seen.add(l);
      u=mod(u+dx[b],w);v=mod(v+dt[b],h);b=turn(u,v,b);}
   assert(u===x&&v===t&&b===a);faces++;
 }
 assert(seen.size===6*w*h&&faces===3*w*h/2);
 assert((2-w*h+3*w*h-faces)/2===1+w*h/4);torus++;
}
assert(torus===36);
```
