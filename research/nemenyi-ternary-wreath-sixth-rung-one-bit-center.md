# The sixth ordinary ternary tournament rung has a one-bit center

Continue the [fifth-rung replay](https://github.com/eliottcassidy2000/math/blob/4e280b7a81cd99f41d167a7c9ec4104c56c861aa/research/nemenyi-ternary-wreath-fifth-rung-221184.md). The unmarked tower of C₃ wr C₃ has

    |G₆| = 2,337,836,598,558,720 = 432 · 2⁸ · 2²⁰ · 20,160,
    Z(G₆) ≅ C₂.

The sixth rung is therefore still not complete.

## The fifth kernel and a direct product

Let Q=P⋊L be the complete order-432 quotient, and J the order-512 kernel at rung five. In the fifth-rung replay J is given by the triples in L (the array name in the replay). Its center Z has order 16. Appending the checks below to that replay verifies two additional statements.

1. In coordinates J/Z=F₂⊕F₂⁴, and Z=F₂⁴, the square map is q(t,w)=tw. Its polarization is the commutator, so [J,J]=Z. One can equivalently present J as (C₂⁴×C₂⁴)⋊C₂ with the final involution exchanging the two banks. The five coordinate lifts and four central basis elements give normal forms of size 512.
2. The action of Q is inner on J. Both named generators of its semidihedral complement act by conjugating with the same involution h (index 128 in the replay, the map R with both lift offsets zero). Indeed conjugating an automorphism (B,u,v) by the inner action of a quotient generator l changes it by the left inner correction from d(l)⁻¹, as follows from α i(l) α⁻¹=i(α(l)). The appended checks compare both corrections on all 512 elements. The Heisenberg part acts trivially.

The action therefore lifts to a homomorphism Q→⟨h⟩: send a and s to h and P to 1. Replacing the embedded Q by its inverse lift times itself gives a commuting complement. Thus G₅=J×Q as an ordinary group, not just a semidirect product description.

## Count and center of the next rung

The center and the commutator subgroup of J are both Z. An automorphism of J induces a pair of linear transformations on J/Z and Z preserving q, and the kernel of this read consists of arbitrary central shifts Hom(F₂⁵,F₂⁴), of size 2²⁰. Conversely a pair preserving squares and commutators lifts: send the five coordinate lifts and four named central elements to representatives of the selected images. The order, commutator and centrality relations reduce every word to the 512 specified normal forms, so there are no further relations to check. The map induced on both quotient and center is invertible, making every such lift an automorphism.

The zero set of q is the hyperplane W={t=0} together with (1,0). A preserving pair must preserve W (the unique four-dimensional subspace of zeros) and fix that one extra point. Thus on the quotient it acts by (t,w)↦(t,S w); on Z it must act by the same S. The pair group is GL₄(F₂). Its order is 20,160.

The center of Aut(J) must commute with Inn(J), so its elements act identically on J/Z. Such an element is a central shift, and centrality requires that shift to commute with GL₄(F₂). Its restriction to W can be either zero or the identity; its value at (1,0) must be zero. Thus there is exactly one nontrivial central shift, h₀:(t,w)↦w in the identification with Hom(J/Z,Z). This shift acts trivially on Z. Consequently it also commutes with every mixed map Q→Z at the next rung.

Finally J is characteristic in G₅ because it is the largest normal 2-subgroup (a normal 2-subgroup of Q centralizes its normal P, and C_Q(P)=Z(P)). The automorphism group of J×Q consists of the automorphisms of both factors together with arbitrary Hom(Q,Z). Here Hom(Q,Z)=C₂⁸ because the 2-abelianization of Q is C₂². Its fixed vectors under Aut(J) vanish, since GL₄(F₂) has no fixed vector on Z. It follows that the center of G₆ is the identity and the one nontrivial central shift. In particular the four-dimensional fifth center drops to a one-dimensional sixth center.

## Append to the fifth-rung JavaScript replay
```js
const key=([B,u,v])=>B.join(",")+"/"+u+"/"+v
const ids=new Map(L.map((x,i)=>[key(x),i]))
const M=L.map(x=>L.map(y=>ids.get(key(comp(x,y)))))
const e=ids.get(key([Array.from({length:16},(_,i)=>i),0,0]))
const iv=M.map(r=>r.indexOf(e))
const span=bs=>bs.reduce((a,b)=>a.concat(a.map(x=>M[x][b])),[e])
const w=span([3,12,106,384]), v=span([1,4,16,32,128])
const innerK=k=>[Array.from({length:16},(_,i)=>m(m(k,i),pow(k,3,m,0))),
  m(k,R(pow(k,3,m,0))),m(k,R(pow(k,3,m,0)))]
if(e!==0||new Set(w.flatMap(x=>v.map(y=>M[x][y]))).size!==512||
   w.some(x=>M[x][x]!==e||M[x].some((y,i)=>y!==M[i][x]))||
   v.some((y,i)=>M[y][y]!==w[i&4?(i&3)|((i&24)>>1):0])||
   M[128][128]!==e||L.some((x,i)=>[x[1],x[2]].some(k=>
     key(comp(innerK(pow(k,3,m,0)),x))!==key(L[M[M[128][i]][128]]))))
 throw Error("sixth-rung checks")
console.log("quadratic form and inner action verified")
```
