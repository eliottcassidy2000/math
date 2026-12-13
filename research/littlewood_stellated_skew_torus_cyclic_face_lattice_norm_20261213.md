# Shearing a stellated torus changes the exact cyclic-face loss

Start with the periodic unit square grid, insert one center per square, and join it to all four corners. Count the resulting **specified** triangular faces. More generally let the translation lattice be Λ⊂Z² with shortest nonzero L1-vector of length at least four, so the quotient has no local identifications. Put D=[Z²:Λ]. The exact minimum number of transitive faces on the original quotient is
```
min { |x|+|y| : (x,y) lies in D(1,1)+2Λ }.
```
Thus the torus orientation obstruction is a particular lattice parity coset, and the loss is its shortest Manhattan representative. This extends the [rectangular postman result and fixed-voltage formula](https://github.com/eliottcassidy2000/abstract-structures/commit/78993a0407dfd2ccac6daea9f897eec3afff41a1). It concerns marked faces, not all triangles in a tournament or unrestricted Erdős #600.

## Derivation

The link of a corner has eight vertices, and the link of a center four. All valences are even. By the homology version of the cyclic-face postman criterion, the target is therefore a primal cycle in the mod-two class of the full edge chain E. The four spokes of a square are homologous, relative to their corners, to its two horizontal sides: the difference is the boundary of its bottom and top triangles. Summed over all squares, each horizontal edge occurs twice in these replacements. Hence [E] is the class of the old square-grid edges alone.

The horizontal grid edges are a union of directed periodic walks, orienting each edge one unit to the right. The vertical edges likewise form periodic walks directed up. There are D horizontal and D vertical edges. Lifting those walks, the total displacement is D(1,1)∈Λ. Reduction modulo 2Λ gives the required homology mark.

Any primal mod-two cycle decomposes into closed walks. Orient each walk arbitrarily and lift it. Its displacement belongs to Λ and the sum of displacements is a representative of its mod-two homology class. Every step of the stellation, including a corner-to-center step, has L1 length one; the total walk length is at least the norm of the total displacement. For the reverse inequality, take a shortest lattice representative of the target coset and walk horizontally then vertically by its coordinates in the ordinary grid. This projects to a closed walk of exactly that length. Canceling any repeated edges modulo two does not change the class or increase the length. The homology-constrained postman criterion now gives the stated equality.

For the specific lattice generators h=(m,0), v=(a,n), the full chain has coordinates (n−a,m). Thus
```
loss(m,n,a) = min_(i ≡ n−a, j ≡ m mod 2) ( |mi+aj|+n|j| ).
```
For a prescribed cover class with evaluations (α,β) on (h,v), use (n−a+β,m+α) instead, by Poincaré duality and the fixed-voltage formula. In particular the all-cyclic cover class has evaluations (m,n−a) modulo two; it gives a connected double cover exactly when nonzero. When a=0, the original rectangular answer n(m mod 2)+m(n mod 2) reappears.

## What shear can do

- On any even m×m square torus, an odd shear changes the loss from zero to m. Indeed the target requires odd i and even j; j=0 costs m and nonzero j costs at least 2m.
- Shear can also help: (m,n,a)=(20,5,10) loses ten faces, compared with twenty at a=0. The nearest required lift winds twice in the skew generator, with cancelling horizontal displacement.

The replay below checks all 648 choices 4≤m,n≤12, 0≤a<m. It constructs a grid walk at the claimed minimum, places its dissent edges on incident faces, and solves the resulting face-orientation bits on the original quotient, checking every shared edge. Each face has exactly one grid side, so it pays for at most one dissent. The search over j is finite because n|j| cannot exceed the first admissible bound.

```js
function check(m,n,a){
 const mod=(x,k)=>(x%k+k)%k;
 function V(x,y){const j=Math.floor(y/n);return mod(x-j*a,m)+m*mod(y,n);}
 const faces=[],E=new Map();
 const key=(u,v)=>u<v?u+','+v:v+','+u;
 const add=(u,v,t)=>{const k=key(u,v);if(!E.has(k))E.set(k,[]);E.get(k).push(t);};
 for(let y=0;y<n;y++)for(let x=0;x<m;x++){
  const c=[V(x,y),V(x+1,y),V(x+1,y+1),V(x,y+1)],s=m*n+V(x,y);
  for(let i=0;i<4;i++)faces.push([c[i],c[(i+1)%4],s]);
 }
 faces.forEach((c,t)=>c.forEach((u,i)=>add(u,c[(i+1)%3],t)));
 const p=mod(n-a,2),q=mod(m,2);
 let best=m*p+(n+Math.abs(a))*q,i0=p,j0=q;
 for(let j=-Math.floor(best/n);j<=Math.floor(best/n);j++)if(mod(j,2)===q){
   const i=p+2*Math.round((-a*j/m-p)/2), cost=Math.abs(m*i+a*j)+n*Math.abs(j);
   if(cost<best){best=cost;i0=i;j0=j;}
 }
 let x=0,y=0;const J=new Set();
 function step(u,v){const k=key(V(x,y),V(x+u,y+v));if(J.has(k))J.delete(k);else J.add(k);x+=u;y+=v;}
 const dx=m*i0+a*j0,dy=n*j0;
 for(let t=0;t<Math.abs(dx);t++)step(Math.sign(dx),0);
 for(let t=0;t<Math.abs(dy);t++)step(0,Math.sign(dy));
 if(V(x,y)!==V(0,0)||J.size!==best)throw Error("shortest chain");
 const L=faces.map(()=>[]),defect=faces.map(()=>0);
 for(const [k,[f,g]] of E){if(g===undefined)throw Error("missing incidence");const wire=Number(J.has(k));L[f].push([g,1^wire]);L[g].push([f,1^wire]);if(wire)defect[f]++;}
 const bits=new Array(faces.length).fill(-1),todo=[0];bits[0]=0;
 for(const f of todo)for(const [g,w] of L[f]){const j=bits[f]^w;if(bits[g]===-1){bits[g]=j;todo.push(g);}else if(bits[g]!==j)throw Error("holonomy");}
 if(todo.length!==faces.length||defect.some(z=>z>1)||defect.filter(Boolean).length!==best)throw Error("orientation count");
 return {m,n,a,best,i0,j0};
}
let count=0;
for(let m=4;m<=12;m++)for(let n=4;n<=12;n++)for(let a=0;a<m;a++){check(m,n,a);count++;}
console.log(count,check(6,6,1),check(20,5,10));
```
