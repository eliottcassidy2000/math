# The seventh ordinary rung: a central bit returns as three

Starting with [the sixth-rung structure](https://github.com/eliottcassidy2000/abstract-structures/blob/252fe33515701346239953cbdbca64e95f854cdb/concepts/marked-path-jet-comparison/ternary-wreath-sixth-ordinary-aut-rung.md), the seventh ordinary rung of the unmarked nine-vertex tournament has order **1,571,026,194,231,459,840** and center **C₂³**. This is another noncomplete rung, not an eventual-stopping result.

## Isolating the large factor

Write the sixth group as H×J, with H the complete order-432 group P⋊S, P the normal Heisenberg group of order 27, and
```
J=A⋊G,    G=GL₄(F₂),    U=F₂⁴,    T=End(U),    A=T⊕U³.
```
The action on T is conjugation. To see J is characteristic, P=O₃(H×J) (G is simple and A is a 2-group), and its centralizer is Z(P)×J. There is no homomorphism J→C₃, since A is binary and G is perfect, so J is the unique complement to the characteristic 3-factor in this centralizer. Any automorphism then induces an automorphism of H, which is inner by completeness. After adjusting by H, its only mixing is a homomorphism H→Z(J)=C₂. The quotient S has two binary characters, while P has odd order, so there are four such homomorphisms. They commute with Aut(J), which fixes the order-two center, and with H. The new group is H×Aut(J)×C₂².

## Computing Aut(J)

The normal elementary abelian group A is O₂(J) and hence characteristic. The induced automorphism on G is inner: [the ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/alt/A8/) identifies G=A₈, with one outer class, represented in the matrix chart by inverse transpose. To check it is outer and inadmissible, let U* be the dual representation. The intertwiner dimensions below show Hom_G(U*,U)=Hom_G(U*,T)=0. Thus U is not isomorphic to U*, and twisting A by the outer automorphism puts a U* submodule into the result that A itself does not admit.

After adjustment by G, an automorphism of J consists of an invertible G-module map A→A and a cocycle G→A. The two-generator checks below give the intertwiner dimensions in the order U,U*,T:
```
1 0 0
0 1 0
0 0 2
```
On T the two-dimensional endomorphism algebra is spanned by identity and M↦tr(M)I, whose square is zero in dimension four. Its unit group is C₂. The three natural copies can be mixed by GL₃(F₂); hence the equivariant automorphism group has order 2·168=336. The cocycle dimensions on U and T are 4 and 15, respectively, exactly the dimensions of principal cocycles (fixed subspaces have dimensions 0 and 1). Thus all cocycles are principal. The trace shear acts trivially modulo the scalar line of T. We obtain
```
Aut(J) ≅ C₂ × ((T/⟨I⟩ ⊕ U³) ⋊ (GL₄(F₂) × GL₃(F₂))).
```
The two general linear groups act in the evident ways; in particular the first acts on U as the natural module, the second on the multiplicity three.

The large semidirect factor has trivial center: its quotient has trivial center, U has no fixed points, and a fixed class in T/⟨I⟩ would lift to a matrix whose conjugation defect is a homomorphism G→F₂. Perfectness makes the defect zero, so the matrix was scalar. Therefore Z(Aut J)=C₂ and the total seventh center is C₂³. Its order is 432·4·2²⁷·20160·336.

## Reproducible exact linear certificate

The two matrices generate all 20,160 elements by breadth-first traversal. An intertwiner is constrained on the two generators only. For a cocycle, assign formal variables to its values on those generators, propagate along the left Cayley graph by f(ag)=f(a)+a f(g), then impose equality on every return edge. These constraints are necessary and sufficient: each edge law then holds globally and induction on a positive generator word gives every cocycle equation. The only linear elimination is over F₂.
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
 return {U,D,T};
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
return {hs:["U","D","T"].map(x=>["U","D","T"].map(y=>hom(x,y))),c:["U","T"].map(coc)};
})())
```
