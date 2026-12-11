# Rule 30 on an odd wrap: a one-strip rotation and exactly two winding faces

[Riemann's checkerboard](https://github.com/eliottcassidy2000/math/blob/01f3ae9e951e02a6fa53d78379443b831fbef2b5/05-knowledge/results/riemann_rule30_direct_wires_quadrangular_genus_20261211.md) gives the sharp genus when both periods are even; [Fermat's boundary calculation](https://github.com/eliottcassidy2000/math/blob/f6d60a299187bf1415027f83b5208520be1e7419/05-knowledge/results/fermat_rule30_exact_open_boundary_genus_20261211.md) treats an open seam. For a closed board with one odd period \(b\ge5\) and the other period \(4k\), a patch in just **one** row or column suffices. The minimum orientable genus satisfies
\[
 1+wh/4\ \le\ g_{\min}\ \le\ 1+wh/4+(k-1).
\]
At k=1 this is exact, for arbitrary odd width or odd time height. The construction leaves exactly two long faces when k>1; a smaller genus in that range is not ruled out.

## Mark just the seam

Use Riemann's six directions \(0,1,2,3,4,5\) with offsets \((0,1),(1,1),(-1,1),(0,-1),(-1,-1),(1,-1)\), and its four checkerboard successor rows R. Reverse a dart by adding three and then take the successor at the vertex reached. If space has odd period \(w\), keep R everywhere except the last spatial column. There the four successor rows, indexed by time mod 4, are
\[
 (2,5,4,0,1,3),\quad(3,4,0,5,2,1),\quad
 (1,5,4,0,3,2),\quad(3,0,5,4,2,1).
\]
With time period 4, all faces are quadrangles. The only faces whose lift fails to close in the infinite time coordinate have dart words 5544 and 1221, starting at \((w-2,0)\) and \((w-1,0)\); they wind once in the opposite directions.

If time has odd period \(h\), instead patch its last row. Use \((3,2,0,4,5,1)\) for even x and \((3,0,1,5,2,4)\) for odd x. At spatial period 4 all faces are again quadrangles. The winding words are now 5151 and 4242, starting at \((0,0)\) and \((1,0)\); they wind once around space in opposite directions.

The finite check on the \(5\times4\) and \(4\times5\) bases proves the construction for arbitrary odd period. In the odd coordinate each displayed face has zero lifted displacement; a four-step return uses a coordinate interval of width at most two, since every step changes the coordinate by at most one. Faces that touch the patch therefore depend only on the five consecutive slices centred at it. These agree with the base pattern in signed distance and checkerboard parity when any number of pairs of ordinary slices are inserted. A dart farther than two slices from the patch follows the original infinite-lattice quadrangle. This gives the asserted face counts and winding words, with no search required beyond the two local certificates.

## Lifting proves the general bound

Now cover k-fold in the coordinate of period four, retaining the rotations. Each nonwinding quadrangle lifts to k quadrangles. Each of the two winding quadrangles lifts to one face of length \(4k\), not k short faces. Hence the number of faces drops by exactly \(2(k-1)\) compared with an all-square embedding, giving the upper genus. There are no triangles: a three-step time displacement is odd of magnitude at most three and cannot close modulo any time period at least four. The simple girth-four Euler bound therefore gives the lower genus.

There is another description at time period four that does not use the four-state patch. Group the two even-time copies of each spatial symbol together, and the two odd-time copies together. Their spine is a bipartite graph on \(2w\) sites with the three shift edges from each left site. Every spine edge is replaced by a \(K_{2,2}\), exactly the [White–Craft two-fold interlacement](https://arxiv.org/abs/1308.2935), so the optimal genus \(w+1\) is the spine's cycle rank. More generally at time period four, a symmetric stencil of d distinct residues with connected bipartite spine gives genus \((d-2)w+1\). This identifies a second route to the exact thin-board result; the explicit patch is what controls the two marked windings in taller covers.

## Replay

The small certificates and their covering extensions are checked directly on 132 boards. Their face information depends only on the rotation system, not on a truth-table simplification.

~~~js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]],
 X=[[2,5,4,0,1,3],[3,4,0,5,2,1],[1,5,4,0,3,2],[3,0,5,4,2,1]],
 T=[[3,2,0,4,5,1],[3,0,1,5,2,4]];
const dx=[0,1,-1,0,-1,1],dt=[1,1,1,-1,-1,-1],mod=(a,m)=>(a%m+m)%m;
function run(w,h,which){
 const S=new Set, wind=[],F={}, id=(x,y,d)=>6*(mod(x,w)+w*mod(y,h))+d;
 for(let y=0;y<h;y++)for(let x=0;x<w;x++)for(let a=0;a<6;a++){
  let u=x,v=y,b=a,z=0,word=[];
  if(S.has(id(x,y,a)))continue;
  do{
   let i=id(u,v,b);if(S.has(i))throw Error("face");S.add(i);z++;word.push(b);
   u+=dx[b];v+=dt[b];let j=mod(u,w),k=mod(v,h);
   b=(which==="x"&&j===w-1?X[k%4]:which==="t"&&k===h-1?T[j%2]:R[j%2+2*(k%2)])[(b+3)%6]
  }while(id(u,v,b)!==id(x,y,a));
  F[z]=(F[z]||0)+1;
  if(u!==x||v!==y)wind.push([x,y,word.join(""),(u-x)/w,(v-y)/h]);
 }
 return {w,h,F,wind,g:1+w*h-Object.values(F).reduce((a,b)=>a+b,0)/2}
}
let checks=0,base=[];
for(let odd=5;odd<=25;odd+=2)for(let k=1;k<=6;k++)for(let patch of ["x","t"]){
 let r=patch==="x"?run(odd,4*k,patch):run(4*k,odd,patch);
 let want=1+r.w*r.h/4+k-1;
 if(r.g!==want||r.wind.length!==2||(k===1?r.F[4]!==3*r.w*r.h/2:r.F[4*k]!==2||r.F[4]!==k*(6*odd-2)))throw Error(JSON.stringify(r));
 if(odd===5&&k===1)base.push(r);checks++;
}
console.log({checks,base});
~~~
