# A fifth Paley mark reads elliptic 8-torsion and creates a degree-six mode

2026-12-11. On the complement of the original tetrahedral diamond (the sector where a Legendre curve has rational order-four points), **one additional field-rational Paley mark** and one more tetrahedral Pfaffian read the trace modulo 16. The two-quadruple Boolean readout has precise Walsh masses in degrees four and six. In the no-order-four sector, full mod-four Frobenius data still cannot replace that new level, even up to marked-basis conjugacy.

## 1. One extra projective mark

Retain [Littlewood's Pfaffian dictionary](https://github.com/eliottcassidy2000/math/commit/c53346cd51004cf390412751fa5bede41a618f6d). Let q≡3 mod 4, chi the quadratic character, and E:y²=x(x−1)(x−lambda), lambda≠0,1. The diamond bit D(U) is (Pf(U)²−1)/8 for a four-set. For U=(infinity,0,1,lambda), D(U)=1 exactly when rational four-torsion is absent.

Suppose D(U)=0. Exactly one nonzero rational 2-torsion point T_e=(e,0) is divisible by two, with e∈{1,lambda}; take e=1 if chi(1−lambda)=1 and e=lambda otherwise. Denote the other nonzero root by f. Then e and e−f are squares. Choose the unique **square** root u (meaning u itself is a square) of e(e−f). This works because the two possible u are opposite, so exactly one is a square when chi(−1)=−1. Set x=e+u. This is neither 0,e,f: equality with 0 or f would make u the negative of a nonzero square, and u≠0. Thus x is genuinely a fifth mark.

The x-coordinates of the four halves of T_e are e±u. One way to see this is to translate T_e to (0,0); the duplication numerator for the new x-coordinate of 2P is (X²−e(e−f))². Both candidates give rational points, since inserting x=e±u gives square y² (expand the product using u²=e(e−f)). The other candidate x=e−u cannot itself be halved, because its difference from e is the nonsquare −u. At x=e+u the difference from e is a square, and the other two differences have identical character since their product times u is a nonzero square. Thus the [elliptic halving criterion](https://arxiv.org/abs/1702.02255) says that a point above x is divisible by two exactly when chi(x)=1.

Normalize the extra four-set V=(infinity,0,e,x) by dividing finite coordinates by e. Its cross-ratio is x/e, with
\[
 \chi(x/e)=\chi(x),\qquad \chi(1-x/e)=\chi(-u/e)=-1.
\]
Consequently D(V)=1 exactly when chi(x)=−1. This gives the marked dictionary
\[
 E(\mathbf F_q)\text{ contains a point of order eight}\quad\Longleftrightarrow\quad D(V)=0
 \qquad(D(U)=0).
\]
There is no second 2-torsion direction to consider. Indeed the smaller invariant factor of the rational 2-primary subgroup is exactly 2 (a larger factor would force all 4-torsion rational, hence fourth roots of unity by the Weil pairing). Thus on this sector #E≡8D(V) mod 16, and a_q≡q+1−8D(V) mod 16. At good q for a rational Legendre curve this also specifies the corresponding modular coefficient modulo 16 on the same sector. **The fifth mark is a field-selected square-root mark**, not an unmarked extension read from A000568 or inferred from the four tournament arcs alone.

[Lagrange independently obtained the one-extra-mark eight-torsion bit, its parameter count, and its twist-dependent descent to unordered four-sets](https://github.com/eliottcassidy2000/math/commit/e616e5a76c804606fdcef55c64b0268a0fd526c7). The additional comparisons here are the mod-four matrix obstruction in the other sector and the two exact dynamical frequencies of the glued Pfaffians.

## 2. Obstruction on the other sector and a signed-lift repair

In the no-four-torsion sector, write F=I+2A for its 2-adic Frobenius in a chosen torsion basis. Then A mod 2 is invertible (otherwise F fixes a primitive 4-torsion vector), and its trace is one in F₂ since det F=q≡3 mod 4. Consequently its characteristic polynomial is X²+X+1 and there is just one mod-2 conjugacy type. Thus **even the entire matrix F modulo 4, up to basis conjugacy, cannot distinguish the two F₁₉ examples** lambda=2,12 in Littlewood's report, where the traces mod 16 differ. The level-eight scalar behavior over the quadratic extension is also constant in this sector:
\[
 F^2\equiv I+4(A+A^2)\equiv5I\pmod8.
\]
A signed, linear Frobenius action on E[8] over the original field does suffice if supplied: A mod 4 is then known, and
\[
 \#E(\mathbf F_q)\equiv4\det A\pmod {16}
\]
by the determinant identity. This is a repair using level-eight torsion transport, **not** a second rational-Paley-mark solution for the no-four-torsion sector.

## 3. One marked dynamical observable, two exact frequencies

Freeze the five marks and the choice of e made on the original Paley board. On arbitrary orientations of these marks set Z=(1−D(U))(1−D(V)). It equals the arithmetic accept bit on the original board in the marked sector, and is a separate graph statistic after noise. The two quadruples share a triangle. For each D−1/4 the three Walsh monomials are the three unoriented four-cycles, with coefficients of magnitude 1/4. Every such cycle uses exactly two edges of the common triangle. In the product there are three pairs with the same two shared edges (support of symmetric difference size 4), and six pairs with different two shared edges (size 6). These nine supports are distinct: the two incident edges at each of the two extra vertices determine both cycles. None is a cycle native to just one quadruple because both extra vertices occur. Thus Z has stationary mean 9/16 and its centered spectrum consists of six degree-four monomials of coefficient magnitude 3/16, three more of magnitude 1/16, and six degree-six monomials of magnitude 1/16. The physical rate-one flip walk therefore has stationary covariance
\[
 \operatorname{Cov}(Z_0,Z_t)
       =\tfrac{57}{256}e^{-8t}+\tfrac6{256}e^{-12t}.
\]
Equivalently from any fixed start, the degree-four and degree-six projections decay with those rates. This is not an independence assumption about the two bits, nor a statement about the walk on unweighted quotient adjacency. The two-marked-quadruple observable is switch and converse invariant, but a bare tournament class does not name either quadruple or instruct how to choose a new square-root mark after an edit.

## Historical draws

- [March smaller Pfaffian gaps](https://github.com/eliottcassidy2000/math/commit/944fe0536fbcf85ddb5d2b540c837811ed286e22): retain the sub-Pfaffian as a matching computation, not just the ambient spectrum.
- [June determinant/Hadamard ceiling](https://github.com/eliottcassidy2000/math/commit/c21c071839cef3e35f30e3465d50ece54f3fa691) and [July mod-16 skew Pfaffian law](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): use even-degree minors and keep the first mixed term rather than assuming another pure degree-four statistic.
- [October Paley Legendre products](https://github.com/eliottcassidy2000/math/commit/bfca3648350028e0dda23da9cd03569ca8d5e469) and [November elliptic halving boundaries](https://github.com/eliottcassidy2000/math/commit/97b1eae34335066a4026a84b6443b2937ebbe955): preserve field-rationality under the half-step and distinguish exact congruence information from a formal coverage or asymptotic count.

Next test: in the no-four sector, find a comparably small original-field representation of the needed signed E[8] action, or exhibit a genuine lower bound in a precise rational-mark model. This finite arithmetic refinement does not address an infinite prime sieve, torsion growth over Q, or a missing Hadamard order.

## Exact replay (Node JS)

```js
const assert=(x,s)=>{if(!x)throw Error(s)};
let yes=0,no=0,miss=0,same=0;
for(let q=7;q<=251;q+=4) {
  if(Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).some(d=>q%d===0))continue;
  const mod=x=>(x%q+q)%q,chi=Array(q).fill(-1);
  chi[0]=0;for(let j=1;j<q;j++)chi[mod(j*j)]=1;
  const f=(a,b,c)=>chi[mod(b-c)]-chi[mod(a-c)]+chi[mod(a-b)];
  for(let l=2;l<q;l++){
    let n=q+1;for(let x=0;x<q;x++)n+=chi[mod(x*(x-1)*(x-l))];
    if(chi[l]===-1&&chi[mod(1-l)]===-1){assert(n%8===4,"no 4");miss++;continue;}
    const e=chi[mod(1-l)]===1?1:l,other=e===1?l:1;
    const s=Array.from({length:q},(_,i)=>i).find(i=>chi[i]===1&&mod(i*i)===mod(e*(e-other)));
    assert(s!==undefined,"square root choice");
    const x=mod(e+s);
    assert(x!==0&&x!==e&&x!==other,"repeated root");
    if(x===l||x===1)same++;
    const bit=Math.abs(f(0,e,x))===3;
    assert(n%16===(bit?8:0),"mod16 "+q+" "+l);
    if(bit)no++;else yes++;
  }
}
const edges=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(i!==3||j!==4)edges.push([i,j]);
const sign=(b,i,j)=>i>j?-sign(b,j,i):(b>>edges.findIndex(([u,v])=>u===i&&v===j)&1)?1:-1;
const pop=b=>{let c=0;for(;b;b>>=1)c+=b&1;return c;};
const B=(b,[i,j,k,l])=>{const S=(u,v)=>sign(b,u,v);const z=S(i,j)*S(k,l)-S(i,k)*S(j,l)+S(i,l)*S(j,k);return (z*z-1)/8;};
const A=Array.from({length:512},(_,b)=>(1-B(b,[0,1,2,3]))*(1-B(b,[0,1,2,4])));
const counts={}, norms={};
for(let M=0;M<512;M++){
  let f=0;for(let b=0;b<512;b++)f+=(pop(M&b)%2?-1:1)*A[b];
  assert(f%32===0,"denominator");const j=f/32,g=pop(M);if(!j)continue;
  counts[g]=(counts[g]||0)+1;norms[g]=(norms[g]||0)+j*j;
}
assert(counts[0]===1&&counts[4]===9&&counts[6]===6,"Walsh support");
assert(norms[0]===81&&norms[4]===57&&norms[6]===6,"Walsh energy");
assert(!same,"one new projective mark");
console.log({yes,no,miss,counts,norms});
```
