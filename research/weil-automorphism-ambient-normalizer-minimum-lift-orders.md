# Every ambient order lifts unchanged except the two-bit order-doubling case

Use the [marked action normalizer](https://github.com/eliottcassidy2000/math/blob/e768574dbf6ca6008a14acb0e03df4c05af70a95/research/weil-automorphism-repeated-rank-observable-action-normalizer.md), with residual group C₂²×AGL(V*) and seam bits a,b. The first bit shears u into z; the second moves x by u modulo z. Let a quotient class have order n. Its **least order among ambient linear representatives** is exactly
```
  2n,  if v₂(n)=1 and a=b=1;
  n,   otherwise.
```
There is no restriction on the largest bank Jordan block in this ambient statement. It does not decide the order of lifts of a **specified** middle automorphism, as studied in [the actual marked seam test](https://github.com/eliottcassidy2000/math/blob/46b6365b594906820bb532f187d948aefe5bdade/research/cauchy-tower-marked-seam-and-high-order-obstruction-vanish.md).

## A one-direction correction at every dyadic order

First let the quotient class have dyadic order q. On V⊕〈x〉 its bank map is v=(J,ℓ;0,1) in vector notation: v(w)=Jw+ℓ(w)x, v(x)=x. Let M=J−I and L=v−I, so
```
L^i(w)=M^i w + ℓ M^(i−1)(w) x,   i≥1,
L(x)=0.
```
Choose one otherwise unused center direction t₀∈T and keep the remaining coordinates fixed. Set A=α−I on Z and h:E→Z as follows:
```
A(u)=a z,   A(z)=0,   A(t₀)=b u;
h(x)=b u,   h(w)=b ℓ(w)t₀ on V,   h=0 on U₀.
```
This is a legal normalizer representative for the quotient class. Notice the compensation from the same functional ℓ in the bank seam and the center correction. Put D=d−I. Since A³=0, for q≥4 the only possible nonzero terms in the top-right block of D^q are
```
h L^(q−1) + A h L^(q−2) + A² h L^(q−3).
```
On V the t₀ term vanishes by ℓ M^(q−1)=0 from L^q=0. The u terms are two equal copies of bℓ M^(q−2), and the z terms are two equal copies of abℓ M^(q−3). They all cancel in F₂. The other columns are zero. Thus d^q=I, achieving exactly order q since the class already has that order.

At q=2, direct multiplication of the same block shows D² is zero unless ab=1. In that exception D² adds z to x (and can have other old shear terms), so the marked three-plane forces every representative to have order divisible by four. The preceding q=4 calculation applies unchanged and gives one of order four. The identity case is immediate.

## Add the odd part without changing the dyadic calculation

Inside the quotient, split a cyclic generator into its commuting dyadic part and odd part. The odd part has zero seam bits and acts on the bank quotient with order odd, fixing x. Choose a complement to x invariant under that odd action by averaging a projection; this is an allowed change of the V splitting. Now its bank action is diagonal on V⊕〈x〉 and lifts by that very diagonal matrix, identity on Z. Commutation in the quotient makes the dyadic part's functional ℓ invariant under the odd V action. The representative above therefore commutes with the odd lift on all coordinates: its only V→Z correction is a fixed vector times ℓ. The product has order the product of the two coprime representative orders. The matching lower bounds are quotient order, and in the exceptional case also divisibility by four from the three-plane. This proves the formula.

The small replay checks 135,468 unipotent bank-and-seam choices through five bank bits in the indicated model. The [mixed-clock period calculation](https://github.com/eliottcassidy2000/math/blob/93745683b951da6086bdd3df7048a76d54fe531d/research/euclid-riesel-deck-seam-minimal-lift-period.md) likewise distinguishes an order of a mark from the least order of its lifts, under different operations. The [dyadic higher-order middle obstruction examples](https://github.com/eliottcassidy2000/abstract-structures/blob/55eaa4094475c65958cdd965ca8841cf1b884e10/abstract-concepts/repeated-rank-tower-higher-dyadic-order-lifts.md) show precisely why this ambient construction cannot be substituted for fixed-middle lifts. The [repeated Pascal seam](https://github.com/eliottcassidy2000/abstract-structures/blob/d8d30aedd884c7b2df6fd6df5f8187edcdd1c100/abstract-concepts/repeated-pascal-seam-balanced-best-baseline.md) similarly uses an additional coordinate only after retaining the residual mark. No recurrence is established.

```js
const mul=(A,B)=>B.map(v=>A.reduce((s,c,j)=>s^(v>>j&1?c:0),0));
const id=n=>Array.from({length:n},(_,j)=>1<<j);
function order2(A){let q=1,U=id(A.length);while(A.some((x,i)=>x!==U[i])){A=mul(A,A);q*=2;if(q>32)throw Error("not dyadic");}return q;}
let checked=0;
for(let m=0;m<=5;m++){
 const ij=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)ij.push([i,j]);
 for(let v=0;v<1<<ij.length;v++)for(let l=0;l<1<<m;l++){
  const B=id(m+1);ij.forEach(([i,j],k)=>{if(v>>k&1)B[j]^=1<<i;});
  for(let j=0;j<m;j++)if(l>>j&1)B[j]^=1<<m;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++){
   let q=Math.max(order2(B),a||b?2:1),want=q===2&&a&&b?4:q;
   const D=id(m+4); // first three axes z,u,t0; x is last
   if(a)D[1]^=1;
   if(b){D[2]^=2;D[m+3]^=2;}
   for(let j=0;j<m;j++)D[j+3]=(B[j]<<3)^(b&&(l>>j&1)?4:0);
   if(order2(D)!==want)throw Error([m,v,l,a,b,q,want,order2(D)]);
   checked++;
  }
 }
}
if(checked!==135468)throw Error(checked);
```

## How many ambient classes double?

Write an affine bank map as (B,b₀) on the m-dimensional dual bank, with r the order of its linear part B. Its r-th power is translation by Σ_(i=0)^(r−1) B^i b₀. For odd r all 2^m translations give affine order not divisible by four (the order is r or 2r). For v₂(r)≥2 none do. For r=2s with s odd, define V₁ to be the generalized eigenvalue-one space of B. On V₁, (B−I)²=0, because x^(2s)−1 has multiplicity exactly two at x=1. The displayed sum is B−I there, by pairing consecutive terms, and zero on the complementary primary factors because B−I is invertible there. Thus exactly
```
  2^(m−rank((B−I)|V₁))
```
choices of translation keep the affine order from being divisible by four. For each such affine bank map, precisely one of its four seam pairs forces doubling. This is a separate finite census, not a frequency of events in the actual automorphism tower.

At bank ranks 1, 2, 3 the counts of ambient classes with forced doubling are respectively **2 of 8, 18 of 96, and 924 of 5,376**. Here is a direct affine enumeration that does not rely on the primary-space formula:
```js

const order=(A,t)=>{const n=A.length,apply=v=>A.reduce((s,x,j)=>s^(v>>j&1?x:0),0);
let vs=Array.from({length:n},(_,j)=>1<<j),u=0,q=0;
do{vs=vs.map(apply);u=apply(u)^t;q++;if(q>30000)throw Error("singular");}while(u||vs.some((x,j)=>x!==(1<<j)));
return q;};
const count=n=>{
let orders={},all=0,ok=0;
function walk(A,S){if(A.length===n){for(let t=0;t<1<<n;t++){let o=order(A,t);all++;orders[o]=(orders[o]||0)+1;if(o%4)ok++;}return;}
for(let a=1;a<1<<n;a++)if(!S.includes(a))walk(A.concat(a),S.concat(S.map(x=>x^a)));}
walk([], [0]);return [all,ok,orders];}
const v=[1,2,3].map(count).map(x=>x.slice(0,2));
if(JSON.stringify(v)!=="[[2,2],[24,18],[1344,924]]")throw Error("census");
```
