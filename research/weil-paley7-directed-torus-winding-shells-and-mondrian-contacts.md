# The Paley seven-clock rotates a marked (4,5) winding triple

This extends the [Riesel torus seam](https://github.com/eliottcassidy2000/math/blob/70b583fdf7cc7e40292fd6238f0ab2ad05f41d2a/research/weil-riesel-petersen-seam-torus-and-mondrian-signs.md), which rules out preservation of a single primitive slope by the relevant clock, and the [hidden octad](https://github.com/eliottcassidy2000/math/blob/caf136e9309f526acdbdbc64d119fe0058da7ea5/research/weil-paley7-face-code-full-metric-and-hidden-octad.md), which forgets orientation. A directed winding measurement in a named lattice recovers information that neither reachability nor the unordered faces preserve.

## Clock and directed height

On the triangular lattice with basis angle 120°, assign label m+2n mod 7 to (m,n). Let K be its kernel. The quotient torus has the seven Paley vertices and forward steps A=(1,0), B=(0,1), C=(−1,−1), with residues 1,2,4. These are the three forward unit directions; the unit triangles (step permutations of ABC) give its faces. The basis u=(2,−1), v=(1,3) of K has determinant 7. Rotation (m,n)↦(−n,m−n) cycles A,B,C and acts on the labels by doubling, so it cycles u,v,−u−v.

For any winding class w=(m,n)∈K, a directed lift realizing it has nonnegative step counts (m+r,n+r,r). Minimizing over r gives the exact shortest directed closed-walk length
```
L(m,n)=m+n+3 max(0,−m,−n).
```
In particular the three named primitive slopes u,v,−u−v have forward length 4 and reverse length 5. Each has seven simple directed four-cycles forward and fourteen simple directed five-cycles reverse. For the length-four case the multiset is AAAC up to rotation of the step labels, with four rooted words per origin. For the length-five case it is BBBCC up to rotation, with ten rooted words per origin. These walks are simple: a repeated vertex would split them into two directed closed walks of length at least three each. The 42 directed length-five cycles split into two orbits of 21 under translations and doubling, depending on whether the two minority steps are adjacent cyclically. Reversing every arrow keeps the cyclic faces and the indiscrete reachability topology but swaps the two directed lengths on any named slope.

## Exact winding shells and simple cycles

The number of nonzero winding classes at directed height t>0 is exactly
```
3 (floor(t/7) + 1[t mod 7 ≥ 4]).
```
The reduced step-count triple has a zero coordinate by minimality. On c=0 take a+b=t, 0≤b<t, to avoid double-counting the triangle's corners across its three rotated edges. Its label condition is b≡−t mod 7. For t=7q+s the interval contains q+1 solutions if s≥4, q otherwise. Doubling makes the three sides contribute equally. Thus the number through height 7q+s, including zero, is 1+3(7q(q−1)/2+q(s+4)+max(0,s−3)). Directed walks can revisit vertices; this formula is on homology classes, not the count of simple cycles.

Independent labeled enumeration of **simple** directed cycles gives:
```
length                  3   4   5   6   7
contractible           14   0   0  14   0
essential               0  21  42  21  24
```
Of the 24 essential length-seven cycles, 21 use the same three oriented winding classes as the length-four cycles, now with three extra steps. The other three are the single-direction heptagons. So it is important to distinguish a winding class, its shortest representative, and a particular labeled loop. A primitive class in this torus is not automatically a nontrivial knot in S³; an embedding and its longitude–meridian convention remain additional data.

## Mondrian comparison: 42 tiles is not the contact graph

The [42-tile Lean coordinate witness](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean) and [Slaughter’s 42-tile cross witness](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/four-way-junction/cross42.csv) do not even have isomorphic side-contact graphs. Counting positive-length contacts using integer comparisons gives, respectively, **103** and **110** contacts. The first has 62 interior T-junctions and no cross; the second has 68 T-junctions and exactly one four-way junction, shared by tiles 12, 13, 35, 39. The outer-boundary subdivision counts excluding the corners are 20 and 12. The second witness is a construction, not a minimum claim.

If n is the number of tiles, T and X the interior T- and four-way junction counts, and b the number of outer-boundary subdivisions, Euler gives E=n−1+T+X in the side-contact graph and T+2X=2n−2−b by counting corners. This is a marked-seam comparison, not a bijection between tiles and the 42 essential length-five torus cycles.

## Replay

The loop enumeration below uses the smallest label as the root of each simple directed cycle:
```js
const steps=[[1,0,1],[0,1,2],[-1,-1,4]], out=[];
for(const d of [3,4,5,6,7]){
 const V=new Map();
 function extend(P,dx,dy){const pos=P.at(-1);
  if(P.length===d){for(const [x,y,r] of steps)if((pos+r)%7===P[0]){
    const k=[dx+x,dy+y].join();V.set(k,(V.get(k)??0)+1);
  }return;}
  for(const [x,y,r] of steps){const j=(pos+r)%7;if(j>P[0]&&!P.includes(j))extend(P.concat(j),dx+x,dy+y);}
 }
 for(let k=0;k<7;k++)extend([k],0,0);
 const n=V.get("0,0")??0;out.push([n,[...V.values()].reduce((a,b)=>a+b,0)-n]);
}
if(out.join(";")!=="14,0;0,21;0,42;14,21;0,24")throw Error(out);
```

For the two pinned rectangle sources pass rows `[x0,y0,x1,y1]` as BigInts to:
```js
function audit(R){
const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
let N=0n,E=0,C=new Map(),A=new Set(),L=new Set(),inside=0,ts=0,xs=[],area=0n;
for(const [x,y,X,Y] of R){if(X<=x||Y<=y||x<0||y<0)throw Error("degenerate");N=max(N,max(X,Y));}
for(let i=0;i<R.length;i++){
const [x,y,X,Y]=R[i],w=X-x,h=Y-y;
A.add(String(w*h));area+=w*h;L.add([min(w,h),max(w,h)].join());
for(const v of [[x,y],[x,Y],[X,y],[X,Y]]){const k=v.join();if(!C.has(k))C.set(k,{v,R:[]});C.get(k).R.push(i+1);}
for(let j=0;j<i;j++){const [u,v,U,V]=R[j], ox=min(X,U)-max(x,u),oy=min(Y,V)-max(y,v);if(ox>0n&&oy>0n)throw Error("overlap");if((ox>0n&&oy===0n)||(oy>0n&&ox===0n))E++;}}
let border=0;for(const {v:[x,y],R:q} of C.values()){const c=Number(x===0n||x===N)+Number(y===0n||y===N);if(c===1){border++;continue;}if(c===2)continue;inside++;if(q.length===4)xs.push(q);else if(q.length===2)ts++;else throw Error(q);}
if(A.size!==1||L.size!==R.length||area!==N*N||E!==R.length-1+ts+xs.length||ts+2*xs.length!==2*R.length-2-border)throw Error("check");
return {N:String(N),E,border,inner:inside,t:ts,x:xs};
}
```
