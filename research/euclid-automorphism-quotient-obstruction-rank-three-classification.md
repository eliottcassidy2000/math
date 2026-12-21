# The quotient obstruction reappears at old linear rank three

[Lagrange's quotient vanishing](https://github.com/eliottcassidy2000/math/blob/dc4d63ff71e3fb7d3cf46bedd73a910edecf57ed/research/lagrange-automorphism-tower-displacement-kernel-complete-lift-test.md) applies to the actual rank-five state. For the same diagonal module family the whole small-rank exception law, including the old natural block, is as follows.

Over F₂, let Z=W⊕T with w=dim W≥2 and t=dim T≥2. Let P=Hom(T,W)⋊GL(T,2) act on Z by the center parabolic fixing W pointwise; the independent factor GL(U,2), n=dim U≥3, acts on E=V₀⊕U, with V₀ fixed of dimension v. Then
```
dim H¹(P×GL(U,2), Hom(E,Z)) = wv·1[t=2] + w·1[n=3].
```
The rank-three obstruction is independent of the rank-two center sign obstruction. This classifies the possible quotient module obstruction, not which proposed middle automorphisms realize those classes.

Use the opposite-row argument on A=Hom(T,W) in Lagrange's proof, which works for w≥2 by choosing a distinct row for each row being tested. It kills the T-component of every A-cocycle. An odd Singer cycle in GL(T,2) then kills the remaining W-valued restriction after a coboundary adjustment, since the dual-natural A has no trivial quotient for that cycle. Hence all classes descend to Q′=GL(T,2)×GL(U,2) with values in Hom(E,W). This descent is injective on H¹: a coboundary that is zero on A comes from a coefficient fixed by A.

On the descended module GL(T,2) acts trivially. Commutativity of the two factors shows that the homomorphism from GL(T,2) has image in Hom(E,W)^GL(U)=Hom(V₀,W). Conversely every such homomorphism and every GL(U)-cocycle can be added independently. Perfectness eliminates the GL(T) homomorphism except for the one-dimensional sign at t=2, and eliminates the trivial GL(U) summands for n≥3. The remaining GL(U) term is w copies of the dual-natural H¹. It vanishes for n≥4 by the cited transvection argument, and inverse transpose identifies the dimensions for natural and dual.

## Exact rank-three check

For GL₃(2), give the six transvections t_ij (lexicographic i,j, i≠j) unknown cocycle vectors c_ij, for 18 binary variables. Starting from the identity, propagate the formal linear forms c(gh)=c(g)+g c(h) along every right-multiplication edge; equate all three components whenever a vertex is revisited. Every cocycle gives a solution, and conversely solving these equations gives the product rule on every group element by traversing a word, hence a cocycle. This Cayley-graph elimination gives 168 vertices and constraint rank 14, so the cocycle dimension is four. The coboundary dimension is three, since the natural module has no fixed vectors. One non-coboundary witness is the three-bit sequence (5,3,6,1,2,1), low bit first in each vector.

Compact replay (all arithmetic is binary except the row shifts):
```js
const n=3, I=[1,2,4], ts=[];
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){let t=I.slice();t[i]^=1<<j;ts.push(t)}
const mul=(a,b)=>a.map(x=>b.reduce((v,y,j)=>v^((x>>j&1)?y:0),0));
const key=a=>a.join(','), ix=new Map([[key(I),0]]), g=[{a:I,c:[0,0,0]}], basis=[];
let rank=0;
function insert(x){while(x){let i=31-Math.clz32(x);if(basis[i])x^=basis[i];else{basis[i]=x;rank++;return}}}
for(let i=0;i<g.length;i++)for(let l=0;l<ts.length;l++){
 let {a,c}=g[i], b=mul(a,ts[l]), d=c.map((v,j)=>v^(a[j]<<(n*l))), z=key(b);
 if(!ix.has(z)){ix.set(z,g.length);g.push({a:b,c:d})}
 else d.forEach((v,j)=>insert(v^g[ix.get(z)].c[j]));
}
if(g.length!==168||rank!==14)throw Error([g.length,rank]);
const w=[5,3,6,1,2,1].reduce((s,b,l)=>s^(b<<(n*l)),0);
for(let a of basis)if(a){a&=w;let p=0;while(a){a&=a-1;p^=1}if(p)throw Error("witness");}
```
The witness cannot be a coboundary, since a coboundary at t_12 lies in the first coordinate line, unlike the vector 5. In particular if the fixed plane is two-dimensional, a rank-three old block would retain exactly two independent obstruction bits even when the center rank is at least three.
