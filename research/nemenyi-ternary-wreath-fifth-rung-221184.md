# The fifth ordinary ternary wreath rung has order 221184 and center C₂⁴

Start with the [unmarked nine-point tower through order 6912](https://github.com/eliottcassidy2000/math/blob/9a2f51ce4f0b0b5f1643d64b3521b7fd7776ec21/research/nemenyi-ternary-wreath-fourth-rung-6912.md). In its notation put Q=P⋊L, the complete order-432 quotient (P is Heisenberg of order 27, L=SD₁₆). The group at the fourth rung is G₄=K⋊Q. Here K=D₈×C₂ has 16 elements; below an exhaustive check on this small kernel gives

    G₅ = K' ⋊ Q,    |K'|=512,    |G₅|=221184,    Z(G₅)=C₂⁴.

## The action on K

Use the three cocycle bits (A,B,z) of the fourth-rung calculation: d(a)=A x+z y, d(s)=B x+z y, where Tx=x, Ty=x+y. Record the basis switch as one more bit b. On encoding (A,B,z,b) by A+2B+4z+8b, multiplication is XOR with 3 added exactly when the left b and right z are both 1. The center is the four low-bit words. Conjugation by the lifted Q acts trivially for P. For l=a or s in L it changes the cocycle by the coboundary of d(l), so changes A by z, leaving B,z,b unchanged. Thus both a and s act by R(x)=x XOR 1 when x has bit 4, and by the identity otherwise. The other convention for the sign of that coboundary gives the same answer in characteristic two.

## Why the 16-element calculation is exhaustive

The characteristic Sylow 3-subgroup of G₄ is still P. Its centralizer is K×Z(P), whose 2-primary subgroup K is characteristic. As Q is complete, Aut(G₄) splits over the inner copy of Q supplied by the existing semidirect product; the same argument as at the preceding rung applies. In the kernel an automorphism fixes P pointwise. It is uniquely specified by B₀∈Aut(K), a↦u a and s↦v s. It must satisfy both conjugation equations B₀R=Inn(u)RB₀=Inn(v)RB₀, as well as the three defining relations of L on the new lifts. These tests suffice: the cross relations with P are unchanged, and invertibility on K and Q gives invertibility on G₄.

The replay enumerates B₀ by images of three explicit generators of K, tests those conjugation equations and defining relations, and uses composition to check the center of K'. To find the center of G₅, only this center is relevant because Q is centerless. All 16 central elements of K' are involutions or identity, and their u,v lie in Z(K). Since L fixes Z(K) and P commutes with K, they also commute with inner Q and all survive in Z(G₅). The calculation gives 64 automorphisms of K, 32 admissible restrictions with 16 lifts each, and 16 central kernel elements. No later stabilization claim follows.

## JavaScript replay

```js
const m=(x,y)=>x^y^((x&8)&&(y&4)?3:0)
const R=x=>x^(x&4?1:0)
const pow=(x,n,F,I)=>{let y=I;while(n--)y=F(y,x);return y}
const eq=(a,b)=>a.every((v,i)=>v===b[i])
const A=[]
for(let r=0;r<16;r++)for(let t=0;t<16;t++)for(let c=0;c<16;c++){
  if(m(r,r)||m(t,t)||m(c,c)||m(r,c)!==m(c,r)||m(t,c)!==m(c,t))continue
  const z=pow(m(r,t),2,m,0)
  const B=Array.from({length:16},(_,i)=>{
    const b=i>>1&1
    return [(i&1)^b?c:0,b?z:0,i&4?r:0,i&8?t:0].reduce(m,0)
  })
  if(new Set(B).size===16&&B.every((v,i)=>B.every((w,j)=>B[m(i,j)]===m(v,w))))A.push(B)
}
const F=([k,i,j],[w,h,l])=>[m(k,(i+j)%2?R(w):w),(i+(j?3:1)*h)%8,j^l]
const I=[0,0,0], L=[]
for(const B of A){
  const C=Array.from({length:16},(_,i)=>i).filter(u=>
    B.every((v,i)=>B[R(i)]===m(m(u,R(v)),pow(u,3,m,0))))
  for(const u of C)for(const v of C){
    const a=[u,1,0], s=[v,0,1]
    if(eq(pow(a,8,F,I),I)&&eq(F(s,s),I)&&eq(F(F(s,a),s),pow(a,3,F,I)))L.push([B,u,v])
  }
}
const comp=([B,u,v],[C,w,x])=>[C.map(i=>B[i]),m(B[w],u),m(B[x],v)]
const same=([B,u,v],[C,w,x])=>eq(B,C)&&u===w&&v===x
const Z=L.filter(x=>L.every(y=>same(comp(x,y),comp(y,x))))
if(A.length!==64||L.length!==512||Z.length!==16||Z.some(x=>
    x[1]>3||x[2]>3||!same(comp(x,x),[Array.from({length:16},(_,i)=>i),0,0])))throw Error("count")
console.log(A.length,L.length,Z.length)
```
