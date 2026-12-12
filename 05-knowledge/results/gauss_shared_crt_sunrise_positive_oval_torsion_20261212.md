# Three-mark CRT fibers: the positive elliptic oval and its exact torsion

[Euclid's reciprocal cubic](https://app.slack.com/archives/C0CR5PHT4LR/p1797047843437469?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) and [Euler's sunrise identification](https://app.slack.com/archives/C0CR5PHT4LR/p1797047849490159?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) turn the lift of a repeated product into an elliptic problem at three marks. Here the positive weights are exactly one real component, and all positive torsion shapes admit a closed classification. The torsion that survives is either two repeated-entry shapes or a single geometric-progression shape.

Normalize the source weights by their sum, writing x+y+z=1 and
```
              xy+xz+yz = k xyz,     k=AB/ν .
```
There are no positive solutions for k<9 by AM–HM and the balanced triple is the only one at k=9. Below assume k>9 rational. The origin for the torsion statements is the projective point (1:0:0).

## Positive is exactly the nonidentity real oval

At any positive solution,
```
 yz=x(1−x)/(kx−1).
```
Writing w=(kx−1)(y−z), the equation becomes
```
 w²=(kx−1)(1−x)(−kx²+(k−3)x−1).
```
The last quadratic has discriminant (k−1)(k−9), with two distinct roots in (1/k,1): its vertex lies there, and it is negative at the ends and positive at the vertex. The positive normalized solutions correspond exactly to x between its roots, inclusive. Indeed kx−1>0 there, and the recovered y,z have positive sum and product. Conversely a positive solution forces the same interval. The Möbius change U=1/(1−x), V=wU², followed by X=−4(k−1)U and Y=−4(k−1)V, gives the Weierstrass equation cited by Euler. Shifting X by 4k gives the simpler model
```
 E_k : Y² = u (u²+(k²−6k−3)u+16k).
```
In u, the two endpoints of the positive interval are the two negative roots, and the third root is u=0. Consequently the positive component is literally the bounded oval, i.e. the nonidentity component of E_k(R). Its rational points exist precisely if E_k(Q) maps onto the real component group. If one exists and the rank is positive, there are infinitely many: translate that point by even multiples of a nontorsion point, which stay on the same oval and are distinct. If the rank is zero, the list below gives all possibilities. Positive rank alone is not a claim about which component is met.

## Exactly which positive torsion shapes occur

For rational t>1, up to permutation and normalization:
* When k=5+2(t+1/t), there are exactly two shapes, (1,1,t) and (1,1,1/t). These are six ordered positive torsion points in total. Each displayed shape with its unique entry first corresponds to a point of order two.
* When k=(1+t+1/t)², there is exactly one shape, (1,t,t²). Its six permutations are the six ordered positive torsion points. Taking the middle entry as x gives a point of order four.
* At every other k>9 there are no positive torsion points. The two displayed parameter loci do not intersect.

**Proof.** The coordinate 3-cycle acts without fixed points on the smooth cubic: its only projective eigenvectors are (1,1,1) and the two vectors (1,ω,ω²), (1,ω²,ω), possible on the cubic only at k=9 and k=0 respectively. The quartic model has four distinct branch roots for k>9, so its irreducible plane cubic model has genus one and is smooth. A fixed-point-free elliptic automorphism is a translation: if its linear part is not the identity, subtraction of that part is a nonzero isogeny and the fixed-point equation is solvable over the algebraic closure. Thus the 3-cycle is translation by rational 3-torsion. The point (u,Y)=(0,0) is the identity component's nonzero point of order two; in projective coordinates it is (0:1:−1). The subgroup they generate consists of the six coordinate and infinity boundary points. They are all on the identity component, since the bounded oval corresponds entirely to positive weights. Swapping y,z is inversion, and the other transpositions differ from it by cyclic translations.

By [Mazur's rational torsion theorem](https://pmihes.centre-mersenne.org/articles/10.1007/BF02684339/), the torsion group is C6, C12, or C2×C6. The last case occurs exactly when the quadratic in u splits over Q. Its discriminant is (k−1)³(k−9), so this is equivalent to (k−1)(k−9) being a square. Writing (k−5)²−r²=16 gives precisely k=5+2(t+1/t), t>1 rational. Both negative roots are rational points of order two on the oval. Equivalently take y=z in the normalized cubic; the two choices give (1,1,t) and (1,1,1/t). Their permutations are all six positive torsion points since the component character is nontrivial on a group of size twelve.

If the torsion is cyclic, a positive torsion point exists exactly when a rational half of (0,0) lies on the oval. Indeed a C12 subgroup can meet the oval only if its generator does, and the triple of such a generator is a half on that same component. Write α=k²−6k−3, β=16k. The duplication formula gives u(2P)=(u(P)²−β)²/[4u(P)(u(P)²+αu(P)+β)]; hence on the oval such a half must have u(P)=−4s where k=s², s>3 rational. Substitution gives
```
          Y²=16s²(s+1)³(s−3).
```
This is rational-solvable exactly when (s−1)²−4 is a square, equivalently s=1+t+1/t, t>1 rational. The triple (1,t,t²) indeed has reciprocal invariant s² and the normalized middle entry x=1/s gives u=−4s. All six permutations are positive torsion, since permutations preserve torsion by inversion and translation and all three entries differ. These exhaust the nonidentity coset. The two loci cannot coexist: rational full 2-torsion together with order four and three would exceed Mazur's possibilities.

For example (1,2,4) realizes the cyclic exceptional value k=49/4. This is a classification on the specific three-weight repeated-product comparison, not a rank bound, not an integer-height estimate, and not an absolute shtuka.

## Four real fibers with no positive rational lift

The real oval is nonempty for every k>9, but the rational component obstruction is genuine. For k=12,13,17,20 the curve E_k has rank zero and torsion C6, so no positive rational lift exists. The two-isogeny descent is short enough to give as a finite certificate.

For Y²=u(u²+a u+b), the standard [two-isogeny descent](https://www.imsc.res.in/~anupdixit/rankproblem.pdf#page=2) uses square classes d dividing b and quartics N²=d M⁴+aM²e²+(b/d)e⁴, with primitive (M,e). The isogenous curve has (a',b')=(−2a,a²−4b). The two rational descent images satisfy |image|·|image'|=2^(rank+2), and contain 1 and the square class of b or b' respectively. On the dual, negative u is impossible since a'<0 and b'>0. On E, the only remaining coset representatives beyond {1,[b]} are −1,2,−2 for these four k. On E' the only possible extra coset is represented by the displayed positive d, or none. Here is the complete obstruction ledger, entries (d,modulus):

```
 k     E exclusions                     E' exclusions
 12    (−1,9), (2,64), (−2,64)          (3,16)
 13    (−1,256), (2,16), (−2,16)        (2,256)
 17    (−1,256), (2,16), (−2,16)        none
 20    (−1,19), (2,64), (−2,64)         (11,16)
```

For each modulus ℓ^e, test all pairs (M,e_var) modulo ℓ^e not both divisible by ℓ. None gives a square. These exclusions give size two on both sides and hence rank zero. None of the four k is a rational square or has (k−1)(k−9) square; the preceding classification puts the torsion on the identity component. Equivalently, setting ν=A=1 and B=k gives an actual real shared-CRT spectral fiber that has no positive rational realization. Repeated products and AB are invariant under the unmarked singular dictionary, so changing the rational allocation of fixed totals cannot fix this failure.

```js
const tests=[
  [12,[[-1,9],[2,64],[-2,64]],[[3,16]]],
  [13,[[-1,256],[2,16],[-2,16]],[[2,256]]],
  [17,[[-1,256],[2,16],[-2,16]],[]],
  [20,[[-1,19],[2,64],[-2,64]],[[11,16]]]
];
let rejects=0;
for(const [k,left,right] of tests) {
 const a=k*k-6*k-3,b=16*k;
 for(const [A,B,rows] of [[a,b,left],[-2*a,a*a-4*b,right]])
 for(const [d,m] of rows){
  const p=[2,3,19].find(p=>m%p===0);
  const mod=x=>((x%m)+m)%m;
  const sq=new Set(Array.from({length:m},(_,i)=>mod(i*i)));
  for(let x=0;x<m;x++)for(let y=0;y<m;y++)if(x%p||y%p){
   const X=mod(x*x), Y=mod(y*y);
   if(sq.has(mod(d*X*X+A*X*Y+(B/d)*Y*Y)))throw Error([k,d,m,x,y]);
  }
  rejects++;
 }
}
console.log(rejects); // 15
```

## Exact replay

The rational arithmetic checks the two repeated shapes and the geometric progression for 127 reduced parameters t>1 with numerator at most 20. It verifies the curve equation and oval, and doubles the geometric example to the specified boundary point.

```js
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function F(n,d=1n){if(d===0n)throw Error("division");if(d<0n){d=-d;n=-n}const g=gcd(n,d);return[n/g,d/g]}
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),neg=x=>[-x[0],x[1]],sub=(x,y)=>add(x,neg(y));
const m=(x,y)=>F(x[0]*y[0],x[1]*y[1]),v=(x,y)=>F(x[0]*y[1],x[1]*y[0]),sq=x=>m(x,x),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const one=F(1n),two=F(2n),three=F(3n),four=F(4n);
function point(a,b,c) {
 const S=a+b+c,x=F(a,S),delta=F(b-c,S),k=m(F(S),add(add(F(1n,a),F(1n,b)),F(1n,c)));
 const X=m(F(-4n),v(sub(k,one),sub(one,x)));
 const Y=m(X,v(m(sub(m(k,x),one),delta),sub(one,x)));
 const u=add(X,m(four,k)),aa=sub(sub(sq(k),m(F(6n),k)),three),bb=m(F(16n),k);
 if(!eq(sq(Y),m(u,add(add(sq(u),m(aa,u)),bb))))throw Error("curve");
 if(u[0]>=0n)throw Error("oval");
 if(Y[0]===0n)return 2;
 const slope=v(add(add(m(three,sq(u)),m(two,m(aa,u))),bb),m(two,Y));
 const U=sub(sub(sq(slope),aa),m(two,u)),V=sub(m(slope,sub(u,U)),Y);
 if(U[0]!==0n||V[0]!==0n)throw Error("double is not boundary 2-torsion");
 return 4;
}
let checks=0;
for(let p=2n;p<=20n;p++)for(let q=1n;q<p;q++)if(gcd(p,q)===1n) {
 if(point(p,q,q)!==2||point(q,p,p)!==2||point(p*q,q*q,p*p)!==4)throw Error("orders");
 checks+=3;
}
console.log(checks);
```
