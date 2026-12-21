# First centerless rung of the ternary tournament tower: eight, but not complete

Write H for the complete group of order 432 in the [seventh-rung calculation](https://github.com/eliottcassidy2000/math/blob/f60dbc11b44261b7845529d1ea4aff86b4d56bd2/research/hardy-ternary-wreath-seventh-ordinary-aut-rung.md). That calculation and [Gauss's independent check](https://github.com/eliottcassidy2000/math/blob/f44af60dbb85c46889e43c1334d7029e22c2446f/research/gauss-ternary-wreath-seventh-rung-module.md) identify rung seven as H×L×C₂³, where, over F₂,
```
U=F₂⁴,  W=F₂³,  Q=End(U)/⟨I⟩,
M=Q ⊕ (U⊗W),  L=M ⋊ (GL(U)×GL(W)).
```
The eighth ordinary rung has order **16,891,673,640,376,656,199,680** and trivial center, but retains an explicit outer automorphism. It is the first centerless rung, not the first complete one.

## The auxiliary factor L is complete

Its normal 2-core is M, since the two quotient groups are nonabelian simple. An automorphism of the quotient cannot interchange the distinct simple factors, and their only possible outer automorphisms are inverse transpose (see the ATLAS for [L₄(2)](https://brauer.maths.qmul.ac.uk/Atlas/alt/A8/) and [L₃(2)](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/)). Neither can lift. Restricting M to GL(U) gives Q and three natural copies; there is no dual submodule by the intertwiner check below. Restricting to GL(W) gives trivial summands and four natural copies, no dual. The natural and dual of GL_d(2) are inequivalent for d≥3: an invariant bilinear form tested on all elementary transvections has every coefficient zero, by choosing the moved index distinct from a tested row and column.

After adjusting by the quotient, a module automorphism must be the identity. The Q block cannot mix with U⊗W because the second factor is trivial only on Q; both blocks have just the scalar endomorphisms. The check below gives End_GL(U)(Q)=F₂, and the tensor block has scalar endomorphisms because each natural factor does. Its cocycles are all principal: the exact check on GL(U) gives cocycle dimensions 15 on Q and 4 on U, equal to the principal dimensions. After subtracting one principal cocycle, the restriction to GL(U) vanishes. The other direct factor can then take values only in the fixed space of GL(U), which is zero. Here Q has no fixed class, since a conjugation defect valued in the scalar line would give a binary character of the perfect GL(U). Thus every automorphism of L is inner, and the vanishing fixed space and centerless quotient give Z(L)=1.

## Rung eight and its surviving outer action

The centerless product H×L is complete. Indeed the normal 3-core P of order 27 is characteristic; its centralizer is Z(P)×L. There is no map L→C₃ (binary kernel and perfect quotient), so L is the unique complement of Z(P) in that centralizer. It is characteristic, as is its centralizer H. The binary character space of H×L has dimension three: H supplies two, while L supplies the one trace functional on Q. For the latter, the trace pairing identifies invariant linear functionals on End(U) with scalar matrices, and trace descends through I in characteristic two.

At rung seven, C₂³ is the entire center and therefore characteristic. Splitting off the automorphisms on the complete quotient gives rung eight as
```
H × L × (Hom(F₂³,F₂³) ⋊ GL₃(F₂)).
```
The last GL₃ acts by postcomposition, on the output. It is faithful with no fixed output vector, so this last factor is centerless. The ratio of consecutive orders is 2⁹·168/2³ = 10752. But precomposition by any nonidentity input-coordinate change gives an outer automorphism of the last factor. For instance it can move a rank-one map's kernel, whereas left multiplication, the entire inner action on the normal additive matrix bank, preserves that kernel. It extends by identity on H and L. This proves the first centerless/first complete distinction directly on the ordinary tower.

## Exact replay

Take T=End(U) and D=U*. The following computes the pairwise intertwiner dimensions on U,D,T,Q, and cocycle dimensions for U,T,Q. It represents Q by 15 bits, eliminating the uppermost diagonal bit with the relation I=0. The columns of the two generator actions suffice for intertwiner equations; cocycles are formal values on the same generators propagated around the full Cayley graph.
```js
console.log((()=>{

const id=0x8421;
const bits=(n,l)=>Array.from({length:l},(_,i)=>(n>>i)&1);
const act=(m,v)=>{let r=0;for(let i=0;i<4;i++)if(v>>i&1)r^=(m>>(4*i))&15;return r};
const mul=(m,n)=>[0,1,2,3].reduce((r,i)=>r|(act(m,(n>>(4*i))&15)<<(4*i)),0);
const tr=m=>{let r=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(m>>(4*i+j)&1)r|=1<<(4*j+i);return r};
const gen=[0x1842,id^0x10];
const mi=gen.map(m=>{for(let n=0;n<65536;n++)if(mul(m,n)===id)return n;});
const reps=gen.map((m,i)=>{
 const U=Array.from({length:4},(_,x)=>act(m,1<<x));
 const D=Array.from({length:4},(_,x)=>act(tr(mi[i]),1<<x));
 const T=Array.from({length:16},(_,x)=>mul(m,mul(1<<x,mi[i])));
 const Q=T.slice(0,15).map(x=>x&32768?(x^id):x);return {U,D,T,Q};
});
function elim(){
 let r=0,M=new Map;
 return {add(x){while(x){const j=x.toString(2).length-1;if(M.has(j))x^=M.get(j);else{M.set(j,x);r++;return;}}},rank(){return r}};
}
function hom(X,Y){
 const n=reps[0][X].length,m=reps[0][Y].length,el=elim();
 for(const g of reps)for(let i=0;i<n;i++)for(let j=0;j<m;j++){
  let t=0n;for(let k=0;k<n;k++)if(g[X][i]>>k&1)t^=1n<<BigInt(k*m+j);
  for(let k=0;k<m;k++)if(g[Y][k]>>j&1)t^=1n<<BigInt(i*m+k);
  el.add(t);
 }
 return n*m-el.rank();
}
function coc(X){
 const n=reps[0][X].length,el=elim(),ini=Array(n).fill(0n),data=new Map([[id,ini]]),queue=[id];
 const formula=(L,g,q)=>Array.from({length:n},(_,i)=>{let x=1n<<BigInt(q*n+i);for(let j=0;j<n;j++)if(g[X][j]>>i&1)x^=L[j];return x;});
 for(let h=0;h<queue.length;h++){
  const g=queue[h],L=data.get(g);
  for(let i=0;i<2;i++){
   const gg=mul(gen[i],g),V=formula(L,reps[i],i);
   if(data.has(gg)){const b=data.get(gg);for(let j=0;j<n;j++)el.add(V[j]^b[j]);}else{data.set(gg,V);queue.push(gg);}
  }
 }
 return [queue.length,2*n-el.rank()];
}
return {hs:["U","D","T","Q"].map(x=>["U","D","T","Q"].map(y=>hom(x,y))),c:["U","T","Q"].map(coc)};
})())
```
