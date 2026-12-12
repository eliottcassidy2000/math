# Norm-circle triple counts pair by elliptic twist in odd field degree

Let q=2^m, and let U be the norm-one circle in F_(q²). For a nonzero point x outside U put b=1/(1+sqrt(N(x))). [Ramanujan's bridge](https://github.com/eliottcassidy2000/math/commit/f733d26c2e76e8640d16415e825a1222bda12483) counts its unordered distinct circle triples by R_b = #E_b(F_q)/6, with
```
t(b)=b³(b+1),  E_b: y²+xy=x³+b x²+t(b)²,  b≠0,1.
```
The following classifies every fiber of the unmarked elliptic invariant t, equivalently of j=1/t² (the standard Weierstrass invariants give c4=1, discriminant t²).

* **Odd m:** every occurring j has exactly two admissible parameters. Their curves are opposite quadratic twists, and their triple counts add to (q+1)/3. Thus the histogram of obstruction counts across outside norm classes is exactly symmetric, not just bounded by Hasse.
* **Even m:** exactly (q−4)/12 occurring j-values have four admissible parameters, and (2q−2)/3 are singletons. A four-fiber is one base-field isomorphism class with full rational 3-torsion; its four parameters mark the four nonzero 3-torsion x-coordinates. A singleton has just one such coordinate. At q=32 this gives 15 opposing pairs. At q=64 it gives 42 singletons and five four-fibers.

These are identities between obstruction counts, not bijections between the corresponding deletion masks or a new trade-radius bound.

## Collision coordinate

For distinct admissible b,c set u=c/b. Solving t(b)=t(c) gives
```
b=(u²+u+1)/(u+1)³,    c=u b.
```
Conversely every u≠0,1 with u²+u+1≠0 yields an admissible collision. The formula makes b nonzero, and equality b=1 would force u³=0; swapping b,c replaces u by 1/u and gives the same argument for c. The ordered pair determines u, so the total count of ordered collisions is q−2, minus two if m is even.

Crucially,
```
b+c = 1 + 1/(u+1) + 1/(u+1)²,
Tr(b+c) = m mod 2.
```
For fixed t the Artin–Schreier change y→y+s x changes the x² coefficient by s²+s. In these normalized Weierstrass forms there are no other identifications at fixed t: the standard coordinate change first forces the scale to one using the xy coefficient, then the x-shift to zero by the y coefficient, and then the y-translation to zero by the x coefficient. Thus the trace of b+c detects opposite twists. Equivalently, for each nonzero x-coordinate the two quadratic equations in y have opposite solvability when the trace is one. Each curve has one point above x=0 and the point at infinity. This gives #E_b+#E_c=2(q+1) without estimating a character sum.

In odd degree, pairwise opposite traces forbid a fiber of size three or more. The total ordered-collision count q−2 then forces every parameter to have exactly one partner. This also pairs actual outside norm classes because b↔N(x) is bijective on the admissible values, and each nonzero norm class has q+1 points.

In even degree, every collision gives isomorphic curves over F_q; the change of y keeps the x-coordinate b² or c² of the rational 3-point. These two distinct coordinates represent independent 3-torsion directions. Their span has four nonzero directions modulo sign, hence four rational x-coordinates. The 3-division polynomial in the original bridge is x⁴+x³+t², so each of those is another b'² with t(b')=t. Taking square roots is unique in F_q, and none is 0 or 1 since t≠0. Thus every nonsingleton has size four. Dividing the total q−4 ordered collisions by 4·3 gives the four-fiber count; subtract the participating parameters for the singleton count.

## The inversion defect has a second, fixed elliptic clock

[The inversion graph comparison](https://github.com/eliottcassidy2000/math/commit/2c6749308a6cf647c3fc75d0fc23e252a221f4af) subtracts the bit Tr(1/N) from R_b in odd field degree, for nonzero product norm N≠1. The twist pairing lets us classify the two defects together. The defect at b is Tr(b/(b+1)), since N=((b+1)/b)². For the ordered collision parameter u above, b+1=u³/(u+1)³, so the two defects are precisely
```
Tr(u^(-3)), Tr(u³).
```
Indeed the first argument b/(b+1) equals u^(-1)+u^(-2)+u^(-3), and swapping b,c inverts u. In odd degree the cube map permutes the nonzero elements, and the ordered collision parameters are all u≠0,1. Thus put w=u³ and read the two signs chi(w),chi(1/w). Each sign separately sums to zero on w≠0,1, since chi(1)=-1 in odd degree. The product sum is Kl(1)−1, where Kl(1)=Σ_(w≠0) chi(w+1/w).

Consequently among the (q−2)/2 **unordered twist pairs**, the counts with total inversion defect 0, 1, and 2 are respectively
```
(q−3+Kl(1))/8,     (q−1−Kl(1))/4,     (q−3+Kl(1))/8.
```
Their two inversion triple counts therefore sum to (q+1)/3 minus that total defect. The varying elliptic twins govern the individual values, while one fixed Kloosterman sum controls how those pairs separate after changing the carrier. Over F_32, Kl(1)=11, so the 15 pairs split 5,5,5. This is a joint statement about norm labels and one-point obstructions, not multi-point compatibility.

## Archive checks and replay

- [Ramanujan's six-torsion bridge](https://github.com/eliottcassidy2000/math/commit/f733d26c2e76e8640d16415e825a1222bda12483) supplied the division polynomial and exact triple count. Removing the 3-torsion mark gives the fibers classified here.
- [The elliptic mirror-guard clocks](https://github.com/eliottcassidy2000/math/commit/bd9a26bb7a41f996392414b29082e0e3f6cc8ad8) also read a binary twist, but the repeated invariant there is a split-clock type. Here collision itself forces the trace of the twist.
- [Gauss's literal norm-circle census](https://github.com/eliottcassidy2000/math/commit/8897765eef86dc9c62ee883ce0272c97e4871e2e) already sees histogram 5,10,10,5 at q=32. Pairing is stronger than the histogram: the parameters with the same j point to the two opposing counts individually.

The published replay checks every admissible parameter through q=1024, both directions of the collision parametrization, the exact fiber types, and the elliptic point-count relation.

```js
console.log((() => {
function audit(m,p){
 const q=1<<m, mul=(a,b)=>{let s=0;while(b){if(b&1)s^=a;b>>>=1;a<<=1;if(a&q)a^=p;}return s;};
 function power(a,k){let v=1;while(k){if(k&1)v=mul(v,a);a=mul(a,a);k>>>=1;}return v;}
 function tr(a){let x=0;for(let i=0;i<m;i++){x^=a;a=mul(a,a);}if(x>1)throw Error("not a field");return x;}
 const F=new Map(),T=new Map();
 for(let b=2;b<q;b++){
  const t=mul(power(b,3),b^1);
  if(!F.has(t))F.set(t,[]);
  F.get(t).push(b);
 }
 for(let u=2;u<q;u++){
  const num=mul(u,u)^u^1;if(!num)continue;
  const b=mul(num,power(power(u^1,3),q-2)),c=mul(u,b);
  if(b<2||c<2||b===c||mul(power(b,3),b^1)!==mul(power(c,3),c^1)||tr(b^c)!==m%2)throw Error([m,u,b,c]);
  if(T.has(b+q*c))throw Error("repeated");
  T.set(b+q*c,u);
 }
 const counts={}, defects=[0,0,0];let pointChecks=0;
 for(const [t,bs] of F){
  counts[bs.length]=(counts[bs.length]||0)+1;
  if(m%2&&bs.length===2){const bit=b=>tr(mul(b,power(b^1,q-2)));defects[bit(bs[0])+bit(bs[1])]++;}
  let k=0;for(let x=1;x<q;x++)k+=1-2*tr(x^mul(t,power(x,q-2)));
  for(const b of bs)for(const c of bs)if(b!==c){
   if(!T.has(b+q*c))throw Error("parameter not onto");
   const a=q+1+(1-2*tr(b))*k, v=q+1+(1-2*tr(c))*k;
   if(a%6||v%6||((m%2)?a+v!==2*(q+1):a!==v))throw Error("point counts");
   pointChecks++;
  }
 }
 if(m%2?(counts[2]||0)!==(q-2)/2||F.size!==(q-2)/2:
  (counts[4]||0)!==(q-4)/12||(counts[1]||0)!==(2*q-2)/3||F.size!==(3*q-4)/4)throw Error([q,counts]);
 if(m%2){
  let k=0;for(let w=1;w<q;w++)k+=1-2*tr(w^power(w,q-2));
  if(defects.join()!==[(q-3+k)/8,(q-1-k)/4,(q-3+k)/8].join())throw Error([m,defects,k]);
 }
 return {q,counts,pairs:T.size,pointChecks,defects};
}
return [[1,3],[2,7],[3,11],[4,19],[5,37],[6,67],[7,131],[8,283],[9,529],[10,1033]].map(([m,p])=>audit(m,p));
})());
```
