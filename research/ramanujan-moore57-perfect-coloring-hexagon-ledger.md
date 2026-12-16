# Conditional Moore-57 perfect colorings: the six-cycle ledger

Assume the [cut-energy equality coloring](https://github.com/eliottcassidy2000/math/blob/6d52b366dd2a05d0d46e260a9736ccf50ffc198c/research/moore57-product-energy-perfect-coloring-gap.md) exists in a Moore-57 graph. The color classes have sizes 1650,1600 and induced degrees 25,24. Let H be the number of pentagons entirely in the larger class and K the number of hexagons there. All thirteen binary hexagon types are affine in (H,K). The smaller class has K+5H−7,823,200 hexagons, and the total across all types is 2,662,660,000. Combining the paired spectral bound with a distinct-path collision count sharpens the necessary window to
```
620360 ≤ H ≤ 1039519,
15602400 ≤ K ≤ 17213877.
```
These are projections of a necessary region, not assertions that any values are realized.

## What each four-edge path completes

Use the [five-cycle ledger and paired spectra](https://github.com/eliottcassidy2000/math/blob/d26e0e4fbad2e05b6a97ba48f641859f459fb1b0/research/moore57-perfect-coloring-pentagon-ledger-and-spectral-pairing.md). A nonbacktracking four-edge path in a girth-five graph is simple. If its endpoints are adjacent they give its pentagon closure. Otherwise in a Moore graph they have exactly one common neighbor for its hexagon closure. This neighbor is outside the path: if it were the middle vertex, a triangle occurs, and if it were next to an endpoint a four-cycle occurs. Thus for a five-bit path word w the two based hexagon counts W6(w0)+W6(w1) sum to P4(w)−W5(w). Rotate a one to the last position and apply this identity recursively. Start W6(000000)=12K and W5(00000)=10H. Dividing by 12 and multiplying by each actual dihedral orbit size yields the thirteen unbased counts; periodic words have smaller orbits and are counted accordingly.

## A discrete lower bound on hexagons, not just a sixth trace

Within one induced color graph of order n and degree d let P(u,v) count the unoriented length-three paths between a fixed unordered nonadjacent pair. Distinct such paths have disjoint interiors by girth: sharing an interior vertex in the same position gives a 4-cycle; sharing one in the opposite position gives a triangle. Every unordered pair of such paths thus makes a hexagon; each hexagon is counted at exactly three pairs of opposite vertices.

There are A=nd(d−1)/2 endpoint pairs whose unique common neighbor in the full graph is inside the color, and B=n(n−1−d)/2−A other eligible pairs. Across the first group the path count sums to 5H_local: these are exactly the five complementary three-edge paths in each local pentagon. Across the other group the sum is nd(d−1)^2/2−5H_local. With m bins and total t, the least possible sum of binom(P,2) is m binom(floor(t/m),2)+(t mod m) floor(t/m), by balancing any two unequal entries. This gives an integer lower bound on local hexagons after adding both groups and dividing by three. The two path bins must not be pooled before applying convexity.

For the upper bound use the nonprincipal adjacency eigenvalues of the color, lying in [−8,7]. Put m_j=Σλ^j and s_j=56m_j−m_(j+1)−m_(j+2). Then Σ(7−λ)(8+λ)(λ²−p(λ))²≥0 for any linear p. Minimization via its 2×2 Gram matrix gives
```
m6 ≤ 56 m4 − m5 − (s2^3 − 2 s1 s2 s3 + s0 s3^2)/(s0 s2−s1^2).
```
Finally tr(A^6)=nd(5d²−6d+2)+12K_local. The first term counts backtracks by the five Dyck path shapes in the d-regular tree. Any remaining six-step closed walk, after removing immediate backtracks, must be a simple hexagon: no shorter even cycle is allowed. Apply both color bounds, using H_small=1,492,800−H and the exact hexagon relation above. The paired spectra make the two translated spectral upper bounds coincide; the split discrete lower bounds in the two colors cut off opposite ends of H. This is why a sixth spectral bound alone is not the whole test.

## The signed contact analogue for the 114-support equality

In the [order-seven plane equality for two colorings](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md), label an exterior two-contact vertex by its unique nonincident point–line pair. This retains more than the total degree, just as the [Hoffman–Singleton signed common-line read](https://github.com/eliottcassidy2000/math/blob/950f38ec7d968926dee2a1d47be56b31c0a62c53/research/ramanujan-hoffman-singleton-incidence-moment-certificate.md) retains the contact roles within a Gram entry. Orient one perfect coloring plus on the 57 plane points and minus on the 57 lines; the other coloring reverses these signs and agrees outside. In the 57×57 array of nonincident pairs, every point row and every line column has exactly **25 plus and 24 minus** cells, by subtracting the eight incident opposite contacts from the respective perfect-coloring degrees. Thus the 2,793 labeled cells have 1,425 plus marks. Of the 343 exterior zero-contact vertices, precisely **168 are plus and 175 minus**. In the [dual-resolved Steiner design](https://github.com/eliottcassidy2000/math/blob/aae7a121601ac93a4d891e2a510316dd30d681d2/research/moore57-minus-eight-integer-eigenvector-projective-plane-equality.md), the sum of plus points in the blocks marked plus is 168·25=4,200, while the analogous sum for minus-marked blocks is 168·32=5,376. The two named resolutions both have the same marked margins. This is an extra marked test on that equality case, not a contradiction or a proof of existence.

```js
const n=[1650,1600],Q=[[25,32],[33,24]];
function paths(w){let r=n[w[0]];for(let j=0;j<w.length-1;j++)r*=Q[w[j]][w[j+1]]-Number(j>=1&&w[j+1]===w[j-1]);return r}
function W(w){if(w.every(a=>a===0))return w.length===5?[0,10,0]:[0,0,12];
 const k=w.indexOf(1),v=[...w.slice(k+1),...w.slice(0,k)], ww=W([...v,0]), pent=w.length===6?W(v):[0,0,0];return [paths(v)-pent[0]-ww[0],-pent[1]-ww[1],-pent[2]-ww[2]]}
function orbit(w){const s=new Set();for(let k=0;k<w.length;k++){const r=w.slice(k)+w.slice(0,k);s.add(r);s.add([...r].reverse().join(""));}return [...s].sort()}
const seen=new Set(),out=[];for(let i=0;i<64;i++){let w=i.toString(2).padStart(6,"0");if(seen.has(w))continue;const ob=orbit(w); for(let a of ob)seen.add(a);const Ww=W([...w].map(Number));if(ob.some(v=>JSON.stringify(W([...v].map(Number)))!==JSON.stringify(Ww)))throw w;out.push([w,ob.length,Ww.map(x=>x*ob.length/12)])}
const S=out.map(x=>x[2]).reduce((a,r)=>r.map((x,j)=>a[j]+x),[0,0,0]);
if(out.length!==13 || S.join()!=="2662660000,0,0" ||
   out.at(-1)[2].join()!=="-7823200,5,1")throw Error("hexagon ledger");
function lo(h,n,d){
 const F=n*d*(d-1n)**2n/2n,A=n*d*(d-1n)/2n,B=n*(n-1n-d)/2n-A;
 const f=(u,s)=>{const k=u/s,r=u%s;return k*(k-1n)/2n*s+k*r};
 return (f(5n*h,A)+f(F-5n*h,B)+2n)/3n;
}
function hi(h,n,d){
 const m=[n-1n,-d,n*d-d*d,-(d**3n),n*d*(2n*d-1n)-d**4n,10n*h-d**5n];
 const s=i=>56n*m[i]-m[i+1]-m[i+2];
 const a=s(0),b=s(1),c=s(2),e=s(3),det=a*c-b*b;
 if(det<=0n)throw Error("Gram determinant");
 const base=56n*m[4]-m[5]+d**6n-n*d*(5n*d*d-6n*d+2n);
 return (base*det-(c**3n-2n*b*c*e+a*e*e))/(12n*det);
}
let first=null,last=null,count=0,minK=null,maxK=null;
for(let h=618918n;h<=1042105n;h++){
 const h1=1492800n-h,k=5n*h-7823200n;
 const A=lo(h,1650n,25n),B=lo(h1,1600n,24n)-k;
 const C=hi(h,1650n,25n),D=hi(h1,1600n,24n)-k;
 if(C!==D)throw Error("paired upper ledger");
 const L=A>B?A:B,U=C<D?C:D;
 if(L<=U){first??=h;last=h;count++;if(minK===null||L<minK)minK=L;if(maxK===null||U>maxK)maxK=U;}
}
if(first!==620360n||last!==1039519n||count!==419160||minK!==15602400n||maxK!==17213877n)throw Error("hex bound");

```

The [earlier Chan–Pak short-cycle fiber ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) likewise separates a labeled cycle count from capacity within the fiber. Here the integer endpoint bins give a physical capacity constraint independent of the sixth spectral positivity bound.
