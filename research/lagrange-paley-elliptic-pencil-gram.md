# A Paley-tournament Gram matrix for elliptic pencils

The [December 19 BSD-rank preprint](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026) claims rank equality over Q. Sections 1.1 and 1.3 distinguish its local point-count inputs from its global mechanism: weighted prime-power counts enter an intersection/height comparison on a common space of sections. The calculation here gives a *local* tournament Gram matrix with genuine elliptic traces as entries. It neither verifies that argument nor produces Mordell–Weil generators.

The archive's [marked Paley( q³ ) cubic-root triangle](https://github.com/eliottcassidy2000/math/commit/7e7977d3957651a31bd2befa091344c16bdb92e4) reads an irreducible cubic one trace at a time. The [seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/8f7b3c5f5646aacf1c45cf919455b54fef9934d2) emphasizes keeping named data rather than identifying converse or switching classes. Here the cubics are split and the ambient tournament has only q vertices. Keeping the labels lets us pair whole families of traces.

## The marked read

Let q be an odd prime power with q=3 mod 4. Write χ for the quadratic character (χ(0)=0), and use A[u,x]=χ(x−u), positive on the arc u→x. Write 1 for the all-ones column and J=11ᵀ. The elementary quadratic sum gives Σ_x χ((x−u)(x−v))=−1 for u≠v: completing the square, the corresponding conic has q−1 points, by factoring a difference of two squares. Therefore A1=0, Aᵀ=−A and AᵀA=qI−J.

For a pair e={a,b} let w_e(x)=A[a,x]A[b,x]. Off e it is +1 when a and b see x on the same side and −1 otherwise, and its sum is −1. Define t_e=−Aw_e. At c∉e this is the Frobenius trace of y²=(x−a)(x−b)(x−c): each x contributes 1+χ of that product, and there is one point at infinity. At c=a,b the same character sum supplies the two explicit seam entries χ(a−b),χ(b−a), not elliptic traces. The affine inversion is exact: At_e=q w_e+1.

Another way to read one entry is four times (common sources minus common sinks) over the marked triple. Indeed if N_i counts x outside the triple with i incoming arrows from the marks, then 3N₃+N₂−N₁−3N₀=0 by regularity and cancellation of edges inside the marks. Expanding the product of the three signs gives t_e(c)=4(N₀−N₃).

## Two overlapping pencils

For any pairs e,f, their full dot product is
```
<t_e,t_f> = q <w_e,w_f> − 1.
```
If e,f are disjoint, let C be the smooth projective curve y²=∏_{r∈e∪f}(x−r). Its quartic is split and monic; it has genus one and two rational points at infinity. Thus <w_e,w_f>=−1−a_q(C), and
```
<t_e,t_f> = −q a_q(C) − q − 1.
```
The correction −q−1 matters: it includes the extra point at infinity and the removal of the constant tournament mode.

If e={a,b}, f={a,d}, b≠d, the factor (x−a)² can be dropped except at x=a. The dot product is then −q−1−qχ((a−b)(a−d)). For b=d it is q(q−2)−1, since w_e has two zeros. In particular the q−1 pencil vectors based at a single anchor a have Gram matrix
```
G = q² I − (q+1) J − q rrᵀ,   r_b=χ(a−b), b≠a.
```
Here 1 and r are orthogonal and each has squared norm q−1. The spectrum is 1,q, and q² with multiplicity q−3. Hence these vectors form a real basis of the entire zero-sum space on q vertices. Over the integers their lattice has index q^(q−3) in the zero-sum lattice: the latter has basis e_i−e_q with Gram determinant q, while det G=q^(2q−5). This is a finite-field family rank, not a rank for rational points on any one of the curves. The comparison with Section 1.3 of the preprint is structural: overlapping input conditions generate a Gram entry, but this tournament matrix has no cross-prime comparison of sections or arithmetic heights.

## Replay

The following integer replay over seven small prime fields checked 3,742 pencils and 122,404 anchored Gram entries.

```js
const check = function(){
 const dot=(u,v)=>u.reduce((a,x,k)=>a+x*v[k],0);
 let pencils=0,cross=0;
 for(const q of [3,7,11,19,23,31,43]){
  const F=Array.from({length:q},(_,x)=>x),mod=x=>(x%q+q)%q;
  const sq=new Set(F.slice(1).map(x=>x*x%q)),chi=x=>mod(x)===0?0:sq.has(mod(x))?1:-1;
  const A=F.map(c=>F.map(x=>chi(x-c)));
  for(const a of F){
   const B=F.filter(b=>b!==a),T=B.map(b=>F.map(c=>-F.reduce((s,x)=>s+chi((x-a)*(x-b)*(x-c)),0)));
   for(let i=0;i<B.length;i++){
    const b=B[i],u=T[i];pencils++;
    if(F.some(x=>dot(A[x],u)!==q*chi((x-a)*(x-b))+1))throw Error('inversion');
    for(let j=0;j<B.length;j++){
     const d=B[j];cross++;
     if(dot(u,T[j])!==q*q*(b===d)-q-1-q*chi((a-b)*(a-d)))throw Error('Gram');
    }
   }
  }
 }
 return {pencils,cross};
};
console.log(check());
```
