# The sixth ternary wreath rung: an inner twist disappears and the center drops back to C₂

The [order-221184 fifth rung](https://github.com/eliottcassidy2000/math/blob/d6fb0e8b4a8f823bd8d28c303bc6193ab27c9a44/research/gauss-ternary-wreath-fifth-ordinary-aut-rung.md) splits as (C₂⁴ wr C₂)×K, with K the same complete group of order 432. The two named quotient generators act by the *same inner automorphism* on the 512-element register. This time the shared twist can be removed simultaneously.

The sixth rung is
```
((End(W) ⊕ W³) ⋊ GL(W)) × K,    W=F₂⁴,
order 2,337,836,598,558,720,     center C₂.
```
GL(W) acts by conjugation on End(W) and in the natural way on each W. In particular, the earlier center dimension pattern 1,2,4 stops on the very next rung.

## Fifth-register presentation and the simultaneous untwisting

Use the triple indexing (f,u,v) of the previous replay (f is its zero-based index in the array of automorphisms). Take four involutions
```
w1=(2,0,0),  w2=(4,0,0),  w3=(8,0,0),  w4=(0,0,2)
```
and x=(1,8,8). The four w_i commute; z_i=[x,w_i] are independent central involutions. There are exactly 512 distinct normal forms in the five visible bits and four central bits. These relations identify the group as W wr C₂: the two copies of W use generators w_i and xw_i x⁻¹, and x swaps the copies. Each named quotient generator fixes every w_i and sends x↦z₃x, which is conjugation by w₃. Since their common action factors through the character of S with a,b both odd, it lifts to the homomorphism K→⟨w₃⟩. Replacing k by w₃^χ(k)k gives a complement centralizing the register, so the semidirect product is a direct product.

## Ordinary automorphisms after untwisting

In Q=W wr C₂, Z(Q)=Q' is the diagonal W. The quotient Q/Z(Q) has coordinates (w,b) in W⊕F₂ and the square map is q(w,b)=bw in Z(Q). Its zero set is the hyperplane b=0 together with the single remaining zero xZ(Q). This is an intrinsic hyperplane (no other hyperplane lies in that set). Any automorphism of Q acts by M∈GL(W) on that hyperplane, fixes xZ(Q), and acts by the *same* M on Z(Q), by commutators. Every M lifts by applying it on both copies of W. The residual automorphisms are arbitrary central additions on the five generator images, giving Hom(W⊕F₂,W)=End(W)⊕W. Thus Aut Q is that vector group semidirect GL(W).

Q remains characteristic in Q×K: the characteristic normal odd Sylow P has centralizer Q×Z(P), and Q is its unique Sylow 2-subgroup. Since K is complete, an automorphism of Q×K is given by an automorphism of Q, an automorphism of K, and the possible twists K→Z(Q). The latter form W⊕W because K_ab=C₂²; the conjugation changes on K are inner and act trivially on this abelianization. This gives the displayed group. Its center projects trivially to the centerless GL(W) and K; in the binary module, the fixed endomorphisms are the scalar maps (commute with every elementary transvection), and the three natural modules have no fixed vector. Hence its center is one-dimensional.

## Exact replay of the five-generator presentation

The following code is appended to the replay at the fifth rung (it uses its variables kernel, compose, Act). It checks the presentation and both outer actions in the same enumeration conventions.
```js
{
const key=q=>q.join(), Qidentity=kernel.find(q=>key(q)==="0,0,0");
const take=s=>kernel.find(q=>key(q)===s), m=compose;
const gs=["2,0,0","4,0,0","8,0,0","0,0,2","1,8,8"].map(take);
const ws=gs.slice(0,4), x=gs[4], eq=(a,b)=>key(a)===key(b);
const inv=a=>kernel.find(b=>eq(m(a,b),Qidentity)), conj=(a,b)=>m(m(a,b),inv(a));
const zs=ws.map(w=>m(conj(x,w),inv(w)));
if(gs.some(g=>!eq(m(g,g),Qidentity)) || ws.some(a=>ws.some(b=>!eq(m(a,b),m(b,a))))) throw Error("involutions");
if(zs.some(a=>!eq(m(a,a),Qidentity)||kernel.some(b=>!eq(m(a,b),m(b,a))))) throw Error("center");
const words=new Set();
for(let i=0;i<512;i++)words.add(key([...gs,...zs].reduce((q,g,j)=>i>>j&1?m(q,g):q,Qidentity)));
if(words.size!==512)throw Error("normal form");
if([0,1].some(j=>gs.some(g=>!eq(Act(g,j),conj(ws[2],g))))) throw Error("inner twist");
console.log("Sixth rung:",String(432n*20160n*2n**28n));
}
```
