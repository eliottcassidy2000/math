# Fixed exceptional-product square classes cannot synchronize the original quarter-phase rails infinitely

The [original Pell lift](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md) gives infinitely many sharp fourteen-owner boards on each original rail separately. These two fixed seed lifts can coincide at only finitely many values of the original parameter T. More generally, on either of the two price-four strips, allow **every literal offset** in the strip and **any finite collection of product square classes**. There are still only finitely many T at which both rails admit such a product.

This does not disprove simultaneous fourteen-owner banks. One rail can use products outside the fixed square classes (or a different decoder that needs no price-four product). It does show that a finite catalogue of fixed balanced Pell seed factorizations in these strips cannot produce unbounded synchronous boards.

## Four offset menus and their branch points

Take v=6144T+1 and let N_s=2124v²+k_s v with k₊=2791 and k₋=−895. A product at phase y has 4P=yN_s+δ. The [price-four quota](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md) leaves phases y=5546 and 7611. Intersect the two active scale intervals to get these exact offset menus at sufficiently large T:

| Rail and phase | Half-open δ interval | δ mod 4 |
|---|---:|---:|
| plus, 5546 | [−1298,1534) | 2 |
| plus, 7611 | [−885,1947) | 3 |
| minus, 5546 | [−1534,1298) | 2 |
| minus, 7611 | [−1947,885) | 1 |

The replay checks all 2,832 offsets: every quadratic f_s(v)=2124 y v²+k_s y v+δ has nonsquare nonzero discriminant. It is irreducible over Q. A plus and a minus quadratic are never proportional, because their normalized linear coefficients are different. Consequently their roots are four distinct branch points, regardless of the chosen offsets or twists.

## Finiteness

Fix the two strips, offsets and positive square classes G₊,G₋. Simultaneous lifts require f_s(v)=4G_s z_s² with z_s integers. They give an integer point (v,W), with W=4G₊G₋ z₊z₋, on
```
W² = G₊G₋ f₊(v) f₋(v).
```
The squarefree quartic has a smooth affine model of genus one (the double cover of the line branches at the four simple roots). [Siegel's theorem on integral points](https://doi.org/10.1017/S0305004100045904) gives only finitely many such v. A finite union over offsets and square classes is finite. The proof does not determine the finite intersection; for the original seed classes T=1 is one known member. If simultaneous price-four realizations occur for unbounded T, their maximum squarefree kernel must tend to infinity along any such sequence.

The correction is a geometric version of the difference between shared local signatures and a common physical owner: the two separate genus-zero Pell covers do not remain genus zero when their arithmetic parameter is tied together. This is a comparison obstruction for the specified lifts, not evidence against Collatz descent.

## Extension: every optimal fourteen-owner bank has to expose such a product

It is not necessary to assume either bank uses a price-four strip. The quota E+H≥3, where E counts price-four products and H counts price-three scale-0 products, forces an **off-center** product in one of the four named strips on each rail. If E>0 a price-four product is off-center automatically, since its offset residue is nonzero. If E=0, there are at least three products in the two scale-0 price-three strips 7544 and 7708. At most one product per strip has offset zero, so one of the three is off-center.

The additional four off-center menus are:

| Rail and phase | Half-open δ interval | δ mod 4 |
|---|---:|---:|
| plus, 7544 | [−164,1804) | 0, excluding 0 |
| plus, 7708 | [−376,1880) | 0, excluding 0 |
| minus, 7544 | [−1804,164) | 0, excluding 0 |
| minus, 7708 | [−1880,376) | 0, excluding 0 |

The same discriminant check on these 2,108 additional offsets leaves all quadratics irreducible. Consequently the fixed-class obstruction applies to **any** design using fourteen owners on both rails, if each bank has a qualifying off-center product from a finite fixed square-class pool. More intrinsically, in any unbounded sequence of simultaneous optimal boards, take the minimum squarefree kernel among the four strips' qualifying off-center products actually read on each rail. The maximum of those two minima must tend to infinity. This conclusion is independent of the bank's other reads and their factorizations. It does not rule out synchronization using growing squarefree kernels.

## Exact offset and discriminant replay

```js
const A=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const mod=(a,b)=>(a%b+b)%b;
const max=(a,b)=>a>b?a:b,min=(a,b)=>a<b?a:b;
function isqrt(N){
 if(N<0n)return -1n;
 if(!N)return 0n;
 let r=1n<<BigInt(Math.ceil(N.toString(2).length/2));
 while(true){const s=(r+N/r)/2n;if(s>=r)return r;r=s;}
}
const expected=[[-1298n,1534n,2n],[-885n,1947n,3n],[-164n,1804n,0n],[-376n,1880n,0n],[-1534n,1298n,2n],[-1947n,885n,1n],[-1804n,164n,0n],[-1880n,376n,0n]];
let t=0,n=0;
for(const [r,j] of [[297n,4915n],[1227n,1229n]]){
 const d=A.map(a=>mod(a*j-4n*r,6144n));
 for(const y of [5546n,7611n,7544n,7708n]){
  const active=A.map((a,i)=>[a,i]).filter(([a])=>y%a===0n);
  const L=active.map(([a,i])=>-y/a*d[i]).reduce(max);
  const H=active.map(([a,i])=>y/a*(48n-d[i])).reduce(min);
  const rem=mod(-y*j,4n);
  if([L,H,rem].some((x,i)=>x!==expected[t][i]))throw Error("strip "+t);
  t++;
  for(let c=L+mod(rem-L,4n);c<H;c+=4n){
   if(c===0n)continue;
   n++;
   const a=2124n*y,b=(j-2124n)*y,D=b*b-4n*a*c,s=isqrt(D);
   if(D===0n||s>=0n&&s*s===D)throw Error("rational root "+t+","+c);
  }
 }
}
if(n!==4940)throw Error("offset count");
```
