# A single Paley prime supports a whole ladder of hidden torsion layers

[Fermat's sharp threshold](https://github.com/eliottcassidy2000/math/commit/dda5ed05431a1cd8a53052f7ada55400a9bed5f5) chooses the first prime for one collision. Going in the other direction, **one trace and one prime can host a physical chain of collisions at all depths up to a chosen height**, with consecutive curves joined by actual rational 2-isogenies.

Fix K≥3 and a prime p≡1+2^(2K) mod 2^(2K+1). There are infinitely many by Dirichlet's theorem. Over F_p there exist curves E_K→E_(K−1)→⋯→E_2, with every arrow a rational 2-isogeny, such that each curve is the curve of a literal K4 Paley quartet and
```
trace(E_j)=2,    E_j(F_p) ≅ C_(2^j) × C_((p−1)/2^j).
```
Thus for each 3≤j≤K, two consecutive K4 cards agree in the Frobenius polynomial, in every extension trace, and in all torsion through the rational 2^(j−1) layer. They disagree at layer 2^j over the *same prime*. No assertion about a sixth Fermat prime or characteristic-zero descent is made.

## Start at the prescribed height from an integral order

Take the ordinary trace-2 isogeny class (the prime-field elliptic trace classification), write π=1+2^K θ, and note θ²=−(p−1)/2^(2K) is an odd integer. By [Waterhouse, Theorems 4.1–4.2](https://www.numdam.org/article/ASENS_1969_4_2_4_521_0.pdf), the order Z[θ] containing π occurs as the actual rational endomorphism ring. This gives E_K. The full E_K[2^K] is rational since (π−1)/2^K is integral as an endomorphism. The normalized return on its Tate lattice, θ, is not a scalar modulo 2: if it were cI modulo 2 then θ−c would kill all E_K[2], and thus factor through multiplication by 2 as a rational morphism. This would put (θ−c)/2 in Z[θ], impossible in its integral basis {1,θ}.

There is a direct group certificate: full E[m] over F_p for m prime to p is equivalent to (π−1)/m being an endomorphism, since an isogeny factors through [m] exactly when it kills its kernel. For this order the largest such m is exactly 2^K (compare the coefficient of θ in π−1). Since the total group order is p−1, its smaller invariant factor is 2^K. In fact for any divisor m with m²|(p−1), the separate order Z[(π−1)/m] realizes the whole group C_m × C_((p−1)/m); when 4 divides m the same K4 conversion below applies.

## Each downward move is a genuine neighboring lattice

Suppose F=I+2^j B on T_2(E_j) and B mod 2 is not scalar. Choose a one-dimensional subspace not preserved by B mod 2; this is possible since an operator preserving all lines is scalar. The corresponding order-two subgroup is rational since F≡I mod 2, so quotient by it. In a basis with that line first, the new Tate lattice can be viewed as the old lattice enlarged by the half of its first basis vector. If B=[[a,b],[c,d]] in the old basis, then c is odd, and the new lattice has
```
F'−I = 2^(j−1) [[2a,4b],[c,2d]] .
```
Hence exactly the 2^(j−1) full layer is rational and the next normalized matrix is nonzero nilpotent modulo 2, not scalar. This goes back into the intended recurrence without picking a fresh curve. Isogeny preserves trace and total point count; odd-primary Tate modules are unchanged by a 2-isogeny, so the underlying odd torsion stays cyclic. The displayed group types follow at every rung.

## Convert each rung to an actual K4

Each curve has full rational 4-torsion. Present it as a monic cubic y²=f(x) with three rational roots e_i. The [root halving criterion](https://arxiv.org/abs/1702.02255) makes all differences e_i−e_j squares because every nonzero root point halves. There is a field element h for which all h−e_i are nonzero squares. Indeed normalize neither root nor pole; among the p−3 allowed poles, the three one-bit character sums are each −2, the three pair sums are also −2, and the triple sum is minus the trace. The all-square bucket therefore has (p−15−trace)/8=(p−17)/8 positive entries. Invert about h. The four finite points 0 and 1/(e_i−h) now have all pairwise differences squares (p≡1 mod 4). The transformation changes the monic model only by a square twist because f(h) is itself square, so the Paley quartet carries the original curve.

## Literal checks at two primes of the progression

At p=193 the cards {0,96,138,192} and {0,96,97,192} have rational 8-torsion of orders 32 and 64; their preceding 4-torsion has order 16. At p=257 the cards {0,49,128,256} and {0,16,136,137} have rational 16-torsion of orders 128 and 256, both with full preceding 8-torsion. The replay finds literal witnesses, independently of the endomorphism theorem.

```js
function scan(p,k){
 const M=x=>(x%p+p)%p,V=Array.from({length:p},(_,i)=>i),rt=Array(p).fill(-1),inv=Array(p).fill(0);
 for(const x of V)rt[M(x*x)]=x;
 for(const x of V.slice(1))inv[x]=V.find(y=>M(x*y)===1);
 const result={};
 for(let l=2;l<p;l++){
  if(rt[l]<0||rt[l-1]<0)continue;
  const R=[0,1,l], f=x=>M(x*(x-1)*(x-l)),P=[];
  for(const x of V){const y=rt[f(x)];if(y>=0){P.push([x,y]);if(y)P.push([x,M(-y)]);}}
  if(P.length+1!==p-1)continue;
  const A=M(-1-l);
  function step(P){if(!P||!P[1])return null;const [x,y]=P,s=M((3*x*x+2*A*x+l)*inv[M(2*y)]),X=M(s*s-A-2*x);return [X,M(s*(x-X)-y)];}
  let K=P,hits=[];
  for(let j=1;j<=k+1;j++){K=K.map(step);hits.push(1+K.filter(x=>!x).length);}
  if(hits[k-2]!==2**(2*(k-1)))continue;
  const h=V.find(x=>R.every(e=>x!==e&&rt[M(x-e)]>0));
  if(h===undefined)throw Error("no pole");
  const Q=[0,...R.map(e=>inv[M(e-h)])].sort((a,b)=>a-b);
  if(Q.some((x,i)=>Q.slice(i+1).some(y=>rt[M(y-x)]<0)))throw Error("not clique");
  result[hits[k-1]]={l,h,Q,hits};
  if(Object.keys(result).length>1)return result;
 }
 return result;
}
console.log(scan(193,3),scan(257,4));
```
