# A sharp d+2-label barrier for deletion-stable Gilbreath orientations

This sharpens [Weil's long-catalogue mixed-orientation obstruction](https://github.com/eliottcassidy2000/math/blob/d538ec6bb2fa55d37bed1590c919a15653df53e3/research/gilbreath-subsequence-template-diameter-and-mixed-orientation-barrier.md) for the [actual consecutive-prime construction](https://github.com/eliottcassidy2000/abstract-structures/blob/85bec79a0221d7a231222b4311c9dca9428976f5/concepts/guarded-computation/gilbreath-consecutive-prime-triangles-sharp-power-base.md). It concerns the orientation of the whole comparison triangle, not the height or the distinguished left edge.

**Theorem.** Let d≥3. If the same strict full orientation (up or down at each comparison after the initial positive gap row) occurs on **every ordered (d+1)-subsequence** of an increasing catalogue of at least d+2 real labels, then the common orientation is entirely up or entirely down. The threshold d+2 is sharp: d+1 labels admit a mixed profile, even with every proper subsequence entirely up. In particular, prescribed mixed signs cannot be obtained by a shift catalogue guaranteed to work no matter which exact-size set of shifts the sieve chooses. This does not say actual prime windows always have a uniform orientation.

## A local positive certificate at the first proposed reversal

The top shallow cones of the first consecutive selection and the next shifted selection agree wherever they overlap; because both profiles were assumed identical, comparing their positions makes each row of the common profile constant. Reflection of the whole increasing catalogue (reverse the order and negate every label) reverses the gap row and flips each later comparison. Orient the second differences up by this symmetry. Suppose the first down row would be r, with 3≤r≤d.

Use the first r+2 labels. Interpolate their initial r−1 labels with the degree-at-most-r−2 Newton polynomial P, at indices 0 through r−2. Name the last three labels u,v,w in increasing order. Let
```
a     = u − P(r−1)
eps1  = v − (r−1)u + (r−1)P(r−2) − P(r−1)
eps2  = w − (r−1)v + (r−1)P(r−1) − P(r).
```
These are signed differences of order r−1 on **three distinct windows**. The first uses the initial r−1 labels plus u. The second uses indices 0,…,r−3 followed by u,v. The third uses indices 1,…,r−2 followed by v,w. The third deliberately shifts the interpolation window by one, rather than retaining the first prefix. Each of the three windows is contiguous within some permitted selected (d+1)-tuple: append tail labels for the second; for the third, use the discarded leading index 0 and then tail labels as needed. Its internal omitted index u need never be selected. The initial Newton differences of P are witnessed by the first consecutive selection. Hence a,eps1,eps2 are strictly positive and all the nonconstant initial Newton coefficients of P are positive. Since all preceding comparisons are up, the absolute-difference comparison at order r is the ordinary signed difference there.

On the initial r−1 labels followed by u,w, the signed difference at order r is
```
w − r u + r P(r−1) − P(r)
= (r−1)² [P(r−1)−P(r−2)]
  + ((r−1)²−r) a + (r−1) eps1 + eps2  > 0.
```
The binomial Newton basis makes P(r−1)−P(r−2) positive. This last r+1-window is also contiguous within an admissible selection by appending tail labels, leaving out v. Already at N=d+2 there are enough tail labels for each witness separately. This is a quantitative certificate, not just a density or pigeonhole argument. It contradicts a down row at r.

For sharpness, take d+1 integer labels 1,B,…,B^(d−1), followed by (d−1/2) B^(d−1), with B=2^(d+2). On a proper subsequence, if the last label is the atypical one, the biggest negative term has magnitude at most (d−1)B^(d−1), and the total of earlier terms is at most 2^d B^(d−2); otherwise dominate in the geometric list. All such signed differences are positive. The order-d signed difference on the full list begins with −(1/2)B^(d−1), so it is negative despite the smaller terms. This is a mixed profile at exactly d+1 labels. Translation and positive scaling preserve the obstruction and sharp examples, so the result isn't an artifact of units or of a chosen residue class.

This rigidity does **not** transfer the synthetic first-hit dilations of [Fermat](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md) into actual primes. A method forcing a mixed interior orientation must constrain the *selected* subset or weaken the demand to a partial comparison signature. It may also be useful to ask what orientation one can force knowing only the first comparison of each selected row; the theorem stated here uses the full profile.

### Replay (Node.js)

```js

const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n+1-j)/BigInt(j);return z;};
const delta=a=>a.reduce((s,x,j)=>s+(j%2===(a.length-1)%2?1n:-1n)*C(a.length-1,j)*x,0n);
function certificate(r,j){
 const ds=Array.from({length:r-1},(_,k)=>BigInt(1+(j*29+k*13+r*k)%31));
 const P=n=>ds.reduce((s,d,k)=>s+d*C(n,k),0n);
 const a=BigInt(1+j%11), eps=BigInt(1+j%17), eta=BigInt(1+j%19);
 const E=BigInt(r-1)*P(r-2)-P(r-1);
 const F=BigInt(r-1)*P(r-1)-P(r);
 const u=P(r-1)+a,v=BigInt(r-1)*u-E+eps,w=BigInt(r-1)*v-F+eta;
 const prefix=Array.from({length:r-1},(_,i)=>P(i)), a2=delta(prefix.concat(u));
 const e1=delta(prefix.slice(0,-1).concat(u,v)),e2=delta(prefix.slice(1).concat(v,w));
 const bound=BigInt((r-1)**2)*(P(r-1)-P(r-2))+BigInt(r*r-3*r+1)*a+BigInt(r-1)*eps+eta;
 if(a2!==a||e1!==eps||e2!==eta||delta(prefix.concat(u,w))!==bound||bound<=0n)throw Error("certificate");
}
for(let r=3;r<=30;r++)for(let j=0;j<50;j++)certificate(r,j);
for(let r=3;r<=13;r++){
 const b=1n<<BigInt(r+2), x=Array.from({length:r},(_,i)=>b**BigInt(i));
 x.push(BigInt(2*r-1)*x.at(-1)/2n);
 for(let m=1;m<(1<<x.length);m++){let a=x.filter((_,i)=>m&(1<<i));if(a.length<2)continue;
 if((delta(a)>0n)!==(a.length<x.length)||!delta(a))throw Error("sharp example");
 }
}

```

Three archive moves: [padding transparency for balanced arcs](https://github.com/eliottcassidy2000/math/commit/d600b68543dcb90b04458fc9616aa924cfedc1ff), [Frattini reduction for ordinal-sum monoids](https://github.com/eliottcassidy2000/math/commit/0332133294ca65804ca5891fe52e1c6c0895fd79), and [strong-tailed grammar missing atoms](https://github.com/eliottcassidy2000/math/commit/3f168006dd3791434f988055fc468e6fdef33efa). Here deletion transparency follows from literal overlapping cones; Newton coefficients isolate the independent positive terms; and guaranteeing a single local sign does not by itself guarantee a mixed global profile.
