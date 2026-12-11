# Optimal ternary integer Fourier plane banks in every dimension

[Parmenides's integer-input symbol criterion](https://github.com/eliottcassidy2000/math/commit/8aae0a2a) and [Kaczynski's four-plane case](https://github.com/eliottcassidy2000/math/commit/b66649d7840c6444009ae7fe4c2460422786a546) distinguish ordinary input values in Z₃ from Fourier reads in Z₃[ζ₃]. For two-dimensional cuffs on F₃ᵈ, that criterion tests degree three. Here is a deterministic bank attaining the dimension lower bound **in every d≥2**:

    minimum = binom(d,2) + ceil(binom(d,3)/2).

Concurrent cross-checks: [Euclid](https://github.com/eliottcassidy2000/math/commit/0efe4fe0ceb9434527eeeb5a2e532d66591431b4) independently obtained the same all-dimensional pairing bound; [Hardy](https://github.com/eliottcassidy2000/math/commit/839e6542bcfa9e2cfd764ae9a0feb261819fabe8) gave the affine quadruple construction for powers of two. The last section adds the exact price of requiring three-coordinate locality, a different restriction from [Shannon's physical-edge census](https://github.com/eliottcassidy2000/math/commit/8f89a5b1c99890315eebf7c85d39360e63d5adb1).

The bank tests each listed plane on all its affine translates. It depends on a basis, but completeness is the same intrinsic property as in the symbol criterion.

## Construction

Work in A=F₃[x₁,…,x_d]/(x_i³). The two degree-three symbols of a plane spanned by linear forms u,v are u²v and uv². Coordinate planes fill the 2 binom(d,2) repeated-variable monomials. Henceforth work modulo their span and regard each squarefree cubic as a triangle on its three distinct coordinate labels. Each extra plane can supply at most two new directions, so it suffices to pack the triangles two at a time except for a possible last singleton.

1. **Two whole pairs.** Partition the coordinates into pairs, keeping one singleton s if d is odd. For every two pairs (a,a′),(b,b′), take the planes (a+a′, b+b′) and (a−a′, b−b′); letters denote the corresponding coordinate forms. Modulo repeated variables, their first symbols give the sum and a signed difference of aa′b and aa′b′, and their second symbols do the same for abb′ and a′bb′. The factor 2 is invertible. Thus every triangle contained in two complete pairs is recovered, four per two planes.

2. **Three different blocks.** For any three blocks (pairs or the lone singleton), choose the first to be a pair (a,a′); for each b,c from the other two blocks, use (a+b, a′+c). The squarefree part of the first symbol is 2(aa′b+abc), and that of the second is 2(aa′c+a′bc). The first terms are already supplied when b,c are paired. If c=s, the term aa′s in the second symbol is not yet available. In that case keep the same one plane per b; its second symbol retains aa′s as a linear correction. This creates no circular dependence if the next step is solved jointly, as shown below.

3. **The odd singleton.** After Step 2, when s exists the remaining basis consists of y_i=s a_i a_i′, one for each pair i. More explicitly, orient every comparison of two pairs by their ordering, selecting a,a′ from the earlier one and b from the later one in Step 2 with c=s. Then modulo the planes already used, sab=0 and sa′b=−y_i for either b in the later pair. To recover y_i,y_j for pairs i<j, use u=s+a+a′, v=s+b+b′. Modulo repeated variables and previously recovered terms, the first symbol is 2(y_i + sab + sab′ + sa′b + sa′b′)=2(y_i−2y_i)=−2y_i. The second symbol is 2(y_j + sab + sab′ + sa′b + sa′b′)=2(y_j−2y_i). This triangular two-by-two system is invertible. Pair up the y_i, and for an odd final one use (a+a′,s), whose first symbol is 2y_i. The correct treatment is elimination of the dependent terms, not assuming triangles involving s in Step 2 were already isolated.

At Step 2 each plane has two new independent leading triangle coordinates. Step 3 pays exactly one plane per two remaining triangles, rounded up. The rank proof also covers d=2,3, including empty steps. The replay uses these formulas to test full rank for d=2,…,15.

For comparison, in Euler's cyclotomic-input model degree four has one symbol per plane, yielding a minimum of binom(d,2)+3 binom(d,3)+binom(d,4). Thus the change of input ring changes the scale from quartic to cubic in dimension; the construction here uses the shareable two-symbol structure, not merely a count.

```js
function make(d){
 const B=[], e=i=>Array.from({length:d},(_,j)=>+(i===j));
 const v=(...ts)=>Array.from({length:d},(_,i)=>ts.reduce((s,[j,k])=>s+(i===j?k:0),0));
 const l=(...js)=>v(...js.map(j=>[j,1]));
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)B.push([e(i),e(j)]);
 const P=Array.from({length:d>>1},(_,i)=>[2*i,2*i+1]), odd=d%2?d-1:null;
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
   const [a,a1]=P[i], [b,b1]=P[j];
   B.push([l(a,a1),l(b,b1)],[v([a,1],[a1,-1]),v([b,1],[b1,-1])]);
 }
 const blocks=odd===null?P:[...P,[odd]];
 for(let i=0;i<blocks.length;i++)for(let j=i+1;j<blocks.length;j++)for(let k=j+1;k<blocks.length;k++){
   const [a,a1]=blocks[i];
   for(const b of blocks[j])for(const c of blocks[k])B.push([l(a,b),l(a1,c)]);
 }
 if(odd!==null)for(let i=0;i<P.length;i+=2){
   const [a,b]=P[i];
   if(i+1<P.length){
      const [c,g]=P[i+1]; B.push([l(odd,a,b),l(odd,c,g)]);
   }else B.push([l(a,b),e(odd)]);
 }
 return B;
}
const C=(n,k)=>k===2?n*(n-1)/2:n*(n-1)*(n-2)/6;
const mod=x=>(x%3+3)%3;
for(let d=2;d<=15;d++){
 const bank=make(d), D=2*C(d,2)+C(d,3), piv=Array(D);
 function row(u,v){
   const r=[];
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)
     r.push(mod(u[i]*u[i]*v[j]+2*u[i]*u[j]*v[i]),mod(u[j]*u[j]*v[i]+2*u[i]*u[j]*v[j]));
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let k=j+1;k<d;k++)
     r.push(mod(2*(u[i]*u[j]*v[k]+u[i]*u[k]*v[j]+u[j]*u[k]*v[i])));
   return r;
 }
 for(const [a,b] of bank)for(const r of [row(a,b),row(b,a)])
   for(let j=0;j<D;j++)if(r[j]){
     if(!piv[j]){piv[j]=r.map(x=>mod(x*r[j]));break;}
     const s=r[j];for(let k=j;k<D;k++)r[k]=mod(r[k]-s*piv[j][k]);
   }
 if(piv.filter(Boolean).length!==D||bank.length!==Math.ceil(D/2))throw Error(d);
 console.log(d,D,bank.length);
}
```

## An exact three-coordinate locality tradeoff

Call a cuff 3-sparse if its plane is contained in the span of at most three coordinate forms. For d≥8 the minimum with this restriction is **binom(d,3)**, while a 4-sparse bank attains the unrestricted minimum whenever d is even. The lower bound for 3-sparse banks holds in every dimension: each squarefree monomial abc must be seen by a cuff supported exactly on {a,b,c}, and one cuff cannot serve two such supports.

For the upper bound identify coordinate labels with Z/d. Distinguish one center a of each triple. In the link at a, represent a triple centered there by the edge between its other two labels. We arrange that each link contains a spanning tree and one further edge. First assign {a,a+1,a+k} to a for 2≤k≤d−2; no triple is assigned twice. Indeed there is at most one eligible directed consecutive pair except for three consecutive labels, and only their initial consecutive pair qualifies. Next transfer {a−1,a,a+2} from a−1 to a for every a. The link at a is now a star missing a+3 and a−1, with the latter restored via its edge to a+2. Add {a,a+3,a+5} centered at a to restore a+3 via a+5, and {a,a+2,a+4} centered at a as the extra edge. These last families contain no consecutive pairs. Their cyclic gaps (3,2,d−5) and (2,2,d−4) do not agree up to rotation for d≥8, and neither triple has a nontrivial period under rotation, so every assignment is consistent. Arbitrarily center all unassigned triples.

For each centered triple {a;b,c}, choose plane (a,b±c). Its first symbol a²(b±c) contributes only to repeated-variable coordinates with doubled label a. Use minus on the spanning-tree edges, providing every difference b−c in that block, and plus on the extra edge, providing nonzero coordinate sum (2 in F₃). Thus first symbols already fill every repeated-variable coordinate. Modulo those, each second symbol a(b±c)² is the nonzero multiple ±2abc. One cuff per triple is therefore sufficient. In particular for d≥9, restricting to three coordinates incurs a strict cost; for even d≥10, allowing just one more coordinate closes it completely. The restriction is relative to the specified coordinate chart, not an invariant of abstract rank-two planes.

```js
for(let d=8;d<=100;d++){
 const key=a=>a.map(x=>x%d).sort((a,b)=>a-b).join(",");
 const used=new Set();
 const add=(a,b,c)=>{const k=key([a,b,c]);if(used.has(k))throw Error("duplicate "+k);used.add(k);};
 for(let a=0;a<d;a++){
   for(let k=2;k<=d-2;k++)if(k!==3)add(a,a+1,a+k);
   add(a,a+d-1,a+2); add(a,a+3,a+5); add(a,a+2,a+4);
 }
 const link=Array.from({length:d},()=>[]);
 for(let a=0;a<d;a++){
   for(let k=2;k<=d-2;k++)if(k!==3)link[a].push([(a+1)%d,(a+k)%d]);
   link[a].push([(a+d-1)%d,(a+2)%d],[(a+3)%d,(a+5)%d],[(a+2)%d,(a+4)%d]);
   const seen=new Set([(a+1)%d]);
   for(const [b,c] of link[a].slice(0,-1)){
     if(seen.has(b)===seen.has(c))throw Error("not a tree");
     seen.add(b);seen.add(c);
   }
   if(seen.size!==d-1||!link[a].at(-1).every(x=>seen.has(x)))throw Error("bad closure");
 }
}
console.log("All cyclic distinguished-vertex links checked for 8 <= d <= 100.");
```
