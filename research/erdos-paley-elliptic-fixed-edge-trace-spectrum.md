# Exact elliptic trace spectrum across a fixed Paley edge

Let q ≥ 7 be a prime power with q ≡ 3 mod 4, let χ be the quadratic character of F_q with χ(0)=0, and put H_(x,y)=χ(x−y), the signed arc matrix of the Paley tournament. Fix distinct vertices a,b, put U=F_q minus {a,b}, and define a completed trace matrix with rows c in U and columns d in F_q:
```
M_(c,d) = Σ_x H_(x,a) H_(x,b) H_(x,c) H_(x,d).
```
When d is outside {a,b,c}, this equals −1−a_q(E), the centered elliptic trace of E: y²=(x−a)(x−b)(x−c)(x−d). The monic quartic has two rational points at infinity. The collision columns/entries are not elliptic curves, but they need no curve information: at d=c the value is −1−H_(c,a)H_(c,b); at d=a it is −1−H_(a,b)H_(a,c), and similarly at d=b. Thus the table uses genuine local elliptic traces and explicit arc-only padding.

The spectrum of MM^T is:
```
0       (multiplicity 1)
3q      (multiplicity 2)
2q+3    (multiplicity 1)
q²      (multiplicity q−6)
```
Its rank is q−3. The sole row dependency, up to scale, has coefficient
```
η(c) = 1 − χ(b−a)χ(c−a) + χ(b−a)χ(c−b),
```
which is determined solely by the named two-edge orientation at c around the marked arc ab. In particular, it is never zero. Deleting **any one** row c makes the remaining completed trace rows independent; the missing row is recovered by this identity. This is a precise edge-seam dictionary, not a rank statement for an elliptic curve over Q, and it is not an assertion about the spectrum after removing the collision entries.

## Proof

Write A=H_[U,U], h_a=H_[U,a], h_b=H_[U,b], f=h_a·h_b entrywise, D=diag(f), and s=χ(b−a). The character orthogonality identity HH^T=qI−J follows because each row has squared norm q−1 and distinct rows have pairing −1. For the latter, after shifting and scaling, the equation z²=x(x−1) has q−1 solutions: factor (2x−1−2z)(2x−1+2z)=1. Therefore its character sum is −1. Since q≡3 mod 4, A is skew. Set B=[1,−s h_a,s h_b]. Deleting the two columns from the orthogonality identity gives
```
A A^T = A^T A = qI−BB^T.
```
All three columns of B have norm² q−2 and mutual inner product 1. For example Σ_U h_a=−s, Σ_U h_b=s, and Σ_U h_a h_b=−1. Thus B^TB=(q−3)I+J_3, with eigenvalues q, q−3, q−3. It follows that A^T A has eigenvalues 0, 3, q with multiplicities 1, 2, q−5, respectively; the null vector is η=B1.

The completed matrix is M=A^T D H_[U,F_q]. Consequently
```
M M^T = q A^T A − (A^T f)(A^T f)^T.
```
Since B^T f=(-1,-1,-1), the projection of f onto im(B) is −η/q and has squared norm 3/q. Its residual lies in the q-eigenspace of AA^T, which is also the q-eigenspace of A^T A. The skew matrix A commutes with both products. Hence v=A^Tf lies in that same eigenspace, and
```
||v||² = q[(q−2)−3/q] = q²−2q−3.
```
The rank-one subtraction only shifts the eigenvalue in the v direction, from q² to 2q+3. All other eigenspaces stay unchanged. The unique dependence then follows, and its nonzero entries (−1,1,3) give the deletion statement.

The earlier [Paley quartic comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md) asks what one local marked face says about one quartic. In contrast, this result gives an exact global linear relation among every completion along one named edge, after adding the explicit collision values. As with a marked bridge in the [order-register fold](https://github.com/eliottcassidy2000/math/blob/731045af4e86fb922bb1f1d46cbe5e364cfea77b/research/lagrange-gold32-unique-geodesic-hull-fold.md), the named seam is retained rather than treating these as unlabelled tournament types.

## Exact prime-field replay

```js

function audit(q,a,b){
 const char=Array(q).fill(-1);char[0]=0;
 for(let i=1;i<q;i++)char[(i*i)%q]=1;
 const H=(x,y)=>BigInt(char[(x-y+q)%q]);
 const V=Array.from({length:q},(_,i)=>i), U=V.filter(i=>i!==a&&i!==b), s=H(b,a);
 const M=U.map(c=>V.map(d=>U.reduce((n,x)=>n+H(x,a)*H(x,b)*H(x,c)*H(x,d),0n)));
 const G=M.map(v=>M.map(w=>v.reduce((n,x,i)=>n+x*w[i],0n)));
 const eta=U.map(x=>1n-s*H(x,a)+s*H(x,b));
 if(V.some((_,j)=>M.reduce((n,v,i)=>n+eta[i]*v[j],0n)))throw Error("null");
 const Q=BigInt(q),eigs=[[1,0n],[q-6,Q*Q],[1,2n*Q+3n],[2,3n*Q]], n=U.length;
 const mul=(A,B)=>A.map(row=>B[0].map((_,k)=>row.reduce((s,a,j)=>s+a*B[j][k],0n)));
 const add=(A,h)=>A.map((row,i)=>row.map((x,j)=>i===j?x+h:x));
 let P=G;
 for(let k=1;k<=4;k++){
  if(P.reduce((s,row,i)=>s+row[i],0n)!==eigs.reduce((s,[m,e])=>s+BigInt(m)*e**BigInt(k),0n))throw Error("moments "+k);
  if(k<4)P=mul(P,G);
 }
 P=G;for(const [,e] of eigs.slice(1))P=mul(P,add(G,-e));
 if(P.some(row=>row.some(Boolean)))throw Error("spectrum");
}
for(const q of [7,11,19,23,31,43])for(const [a,b] of [[0,1],[1,0],[2,q-1]])audit(q,a,b);

```
