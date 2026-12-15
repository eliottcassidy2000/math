# Count minimal Paley repair histories on the pair-incidence graph

The [sharp C−1 switch bound](https://github.com/eliottcassidy2000/math/blob/c24051d087ab6b19c528edf9ab153779d8a03aa6/research/paley-prime-subline-components-exact-switch-connectivity.md) admits an exact count of attaining **histories**, not just the minimum. A history is a sequence of face-level switched pairs, starting from the canonical gluing. Distinguish histories even if they produce the same final pairing.

Let C be the number of original connected components, and e_i(x) the number of physical edge copies in component i over the named unordered direction pair x. On the component set define weights
```
w_ij = Σ_x e_i(x)e_j(x).
```
The number of minimal oriented-preserving histories is **(C−1)! times the weighted spanning-tree count of w**. Here an orientation is fixed on each original component. If both cross-switch choices are permitted (and no orientation condition is imposed), multiply by 2^(C−1).

Indeed a minimal history can only merge current components, since each move can lower their number by at most one. Under a cross merge, the number of physical edges of each named pair in the union is the *sum* of its counts in the two inputs: two edge copies are replaced by two. Between two clusters A,B, the number of oriented cross switches is consequently Σ_{i∈A,j∈B}w_ij, independent of the previously chosen switches. There is just one orientation-preserving matching of the four oriented sides that crosses the two components. With orientation dropped there are two. Consequently the history count follows the same recurrence as adding one edge at a time on a weighted multigraph, always between distinct components of the edges added so far. The chosen edges finish as a spanning tree, and any order of its C−1 links works. This yields the formula without asserting a canonical identification of each physical switched edge with one original graph edge.

## Smaller determinant from direction pairs

Put B=p+1, d=binom(B,2), and let U be the component-by-pair incidence matrix (one when the direction pair occurs in its prime subline, zero otherwise). Each component has the same number k of physical edges above each included pair: k=(p−1)/4 in the nonorientable prime component or (p−1)/2 in the oriented one. Every pair occurs in the same number λ of components by transitivity. Thus the weighted Laplacian of w is
```
k² (dλ I_C − U U^T).
```
This also works when two components have the identical prime subline: their full overlap gives weight k²d, not a single ordinary link. On the set of E=binom(q+1,2) named pairs let L_pair = dλ I_E − U^T U. It is an ordinary weighted Laplacian (different pair columns are joined by their number of shared components). Both graphs are connected by the same incidence connectivity. When C≥E, the nonzero singular-value correspondence gives the exact smaller matrix formula
```
τ(w) = k^[2(C−1)] · (dλ)^(C−E) · E/C · τ(L_pair).
```
To see this take the product of the nonzero Laplacian eigenvalues and divide by the number of vertices on each side. The extra C−E eigenvalues on the component side are all dλ before scaling. The matrix-tree theorem makes τ(L_pair) any cofactor of the pair Laplacian, requiring no enumeration of histories or choices of actual switches.

For the oriented F₂₇ example C=819, E=378, k=1, d=6 and λ=13 (pairs occur on 13 prime sublines). The component exchange graph has degree 72, and its weighted tree factor is exactly 78^441·(6/13) times the 377×377 pair cofactor. All counted oriented histories end in a sphere made from the same marked triangles. The count addresses gluing information omitted by the face list, not a geometric invariant of an unmarked sphere.


## Exact 27-clock evaluation

The pair matrix U^T U for this case has eigenvalues
```
78 once; 6 with multiplicity 26; 36 with multiplicity 27;
10±sqrt(13) with multiplicity 84 each;
13±sqrt(7) with multiplicity 78 each.
```
The exact replay below constructs all 819 prime sublines by completing triples in F₂₇. It verifies on every column the annihilator
`(X−6)(X−36)(X−78)(X²−20X+87)(X²−26X+162)`.
All calculations are integer operations below 2^53: a safe Horner bound is 156^7, using row sum 78 and absolute values of all roots at most 78. The first five power traces are (378,4914,88452,2358720,90987624). The five-by-five multiplicity system has determinant 11275125039360, so these moments give the stated counts uniquely; conjugate root multiplicities agree over the rational matrix.

Consequently the exact number of orientable minimal repair histories is
```
818! · 78^441 · 72^26 · 42^27 · 4611^84 · 4218^78 / 819 .
```
The conjugate pairs contribute 4611=(78−10)²−13 and 4218=(78−13)²−7.

```js

function add(x,y){let z=0,b=1;for(let i=0;i<3;i++,b*=3,x=x/3|0,y=y/3|0)z+=((x%3+y%3)%3)*b;return z;}
function neg(x){return add(x,x);}
function mul(x,y){let a=[],b=[],c=[0,0,0,0,0];for(let i=0;i<3;i++,x=x/3|0,y=y/3|0){a.push(x%3);b.push(y%3);}for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];for(let i=4;i>=3;i--){c[i-3]+=c[i];c[i-2]+=c[i];}return c[0]%3+3*(c[1]%3)+9*(c[2]%3);}
const inv=Array(27).fill(0);for(let i=1;i<27;i++)for(let j=1;j<27;j++)if(mul(i,j)===1)inv[i]=j;
const det=(u,v)=>add(mul(u[0],v[1]),neg(mul(u[1],v[0])));
const V=Array.from({length:28},(_,x)=>x===27?[1,0]:[x,1]);
function block(a,b,c){const A=V[a],B=V[b],C=V[c];const x=det(C,B),y=det(A,C);const D=A.map((t,i)=>add(mul(t,x),neg(mul(B[i],y))));const d=D[1]?mul(D[0],inv[D[1]]):27;return [a,b,c,d].sort((a,b)=>a-b);}
const W=Object.create(null),pairs=[];function pk(a,b){return Math.min(a,b)*28+Math.max(a,b);}
for(let a=0;a<28;a++)for(let b=a+1;b<28;b++){W[pk(a,b)]=pairs.length;pairs.push([a,b]);}
const blocks=new Map;for(let a=0;a<28;a++)for(let b=a+1;b<28;b++)for(let c=b+1;c<28;c++){const p=block(a,b,c);blocks.set(p.join(),p);}
const adj=Array.from({length:378},()=>new Set);
for(const p of blocks.values()){let xy=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)xy.push(W[pk(p[a],p[b])]);for(let a=0;a<6;a++)for(let b=0;b<6;b++)if(a!==b)adj[xy[a]].add(xy[b]);}
const B=adj.map(s=>[...s]);
if(blocks.size!==819||B.some(x=>x.length!==65))throw Error("design");


const f=[1,-166,9781,-275262,4134690,-33860376,141913944,-237455712];
const times=v=>B.map((N,i)=>13*v[i]+N.reduce((s,j)=>s+v[j],0));
const trace=Array(5).fill(0);
for(let j=0;j<378;j++){
 let t=Array(378).fill(0);t[j]=1;let v=[...t];
 for(let k=0;k<5;k++){trace[k]+=v[j];v=times(v);}
 for(let k=1;k<f.length;k++){t=times(t);t[j]+=f[k];}
 if(t.some(x=>x!==0))throw Error("annihilator");
}
const want=[378,4914,88452,2358720,90987624];
if(trace.join()!==want.join())throw Error("trace");
console.log(trace);
```
