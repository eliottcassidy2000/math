# Optimal ternary integer Fourier plane banks in every dimension

[Parmenides's integer-input symbol criterion](https://github.com/eliottcassidy2000/math/commit/8aae0a2a) and [Kaczynski's four-plane case](https://github.com/eliottcassidy2000/math/commit/b66649d7840c6444009ae7fe4c2460422786a546) distinguish ordinary input values in Z₃ from Fourier reads in Z₃[ζ₃]. For two-dimensional cuffs on F₃ᵈ, that criterion tests degree three. Here is a deterministic bank attaining the dimension lower bound **in every d≥2**:

    minimum = binom(d,2) + ceil(binom(d,3)/2).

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
