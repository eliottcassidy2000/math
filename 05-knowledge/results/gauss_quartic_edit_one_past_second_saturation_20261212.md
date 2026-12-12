# One edit past the second star: exact quartic minima in both parities

Write h=floor((n−1)/2), s=2h+1, B=s(n−3)(n−s−1), and let s measure edit distance **after** switching and reversal. For h≥400 the minimum four-cycle sign distance is
```
B+2(n−1)(h+1)(h−2) + {
    2(n−1)(h−2)+4h+4      (n=2h+2),
    4(n−1)(h−3)           (n=2h+1).
}
```
In even order the minimizer consists of two disjoint saturated h-stars and one extra edge joining two leaves of either star. In odd order it consists of one h-star and an (h−1)-star capped by two adjacent edges among its leaves. The entire capped support lies either in the first star's leaf set or outside it. This is the next point after the [exact second-saturation law](https://github.com/eliottcassidy2000/math/commit/39be36eed2ed1fbc16409acf40b3dd3df5387cb7).

## Force the first hub to saturate

Use the [actual-hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f). A minimal support has maximum degree ≤h. For a hub of degree D, the first hub term in (w₄−B)/(2(n−1)) is (s−D)(D−2); the residual pays at least (1−2/h)U_H and all placement terms are nonnegative. We will exclude D<h even against the larger proposed odd correction, which in these units is 2(h−3).

If D≤2h/3, [Hadamard's fractional charge](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a) gives U≥s(s+1−D)/2−s√(s/2)>h²+4h. This is larger than (n−1)/(n−5) times [(h+1)(h−2)+2(h−3)], because the latter is at most h²+3h. The original quartic ledger then excludes F.

If 2h/3<D<h, put x=h−D<h/3 and r=h+1+x. Relative to (h+1)(h−2) the first term loses x(x+3). The residual has maximum degree E≤D. When E≤h/2, the fractional estimate gives U_H≥h²/5: r≥h, the first term in the parenthesis is at least h/4, and √(r/2)≤√(2h/3+1/2)≤h/20 for h≥400. When E≥h/2, use U_H≥(r−E)(E−2), concave in E. At the low endpoint it is ≥h²/4−h. In both cases multiplication by 1−2/h more than covers x(x+3)+2(h−3). At E=D, U_H≥(1+2x)(h−x−2), and the normalized margin is at least
```
x(2h−3x−11+(4x+8)/h) + (1−2/h)(h−x−2).
```
For x≥2 the first term alone is >2(h−11), and adding the final term makes the bound strict against 2(h−3). For x=1 the expression is 3h−19+18/h>2(h−3). This forces D=h.

## Optimize the residual

Let N be the first hub's leaves and H the residual, of r=h+1 edges. Its contribution beyond the first hub is the intrinsic amount
```
G(H)=2(n−5)U_H+4(P_H−2C_H)
```
plus a placement charge 2(n+1−2h)b+4(n−1−2h)c+4L. Here b,c count crossing and exterior residual edges, and L counts residual length-two paths with one endpoint in N.

**Even order.** If E≤h−1, the same fractional and concavity bounds, now with r=h+1, give U_H≥2(h−3) (the E=h−1 endpoint). This is strictly above the desired correction after normalization. Thus E=h and H is an h-star and one other edge. Its center is outside N; otherwise its original degree exceeds h. The intrinsic minimum G₀=2(n−1)(h−2) occurs when the other edge links two of the second star's leaves. If that edge leaves the second leaf set, the intrinsic increases are 6 when it crosses that set and 4 when wholly outside it; apply the hub ledger within H at degree h with one remaining edge. Let k be the number of the second star's leaves in N. Its paths contribute k(h−k) to L, and b≥k. With a the count of H edges entirely inside N, the first placement charge is 4(h+1)−4a+2b+4L, where a≤1. If k≥1, then 2b+4L>4 (use k=h separately), so equality is impossible. With k=0, either the extra edge is entirely in N, saving four in placement but paying four intrinsic, or it is wholly outside and in the second star's leaves, with no intrinsic charge. A crossing edge costs more. This gives exactly the asserted even configurations.

**Odd order.** If E=h, the two hub centers are nonadjacent and their joint cut contains 2h flipped edges, above the half-cut budget n−2=2h−1. Thus E≤h−1. For E≤h−2 the residual fractional and concavity bounds give U_H≥3(h−4) using the endpoint E=h−2, more than enough. For E=h−1, the residual has a second hub and exactly two spare edges. Its intrinsic charge, by the ledger inside H with q=2, is at least 4(n−1)(h−3); equality requires the two spare edges adjacent and both inside the second star's leaf set, since crossing and exterior correction coefficients there are strictly positive. The placement charge in the first hub is subsequently zero exactly when the connected capped star is wholly in N or wholly outside it. Both placements fit on h vertices.

The described supports are minimum representatives: singleton checks follow from the degree cap. In even order every two-vertex cut has half-budget 2h, so degrees suffice. In odd order, the interior case has two high-degree adjacent hubs whose joint cut omits their edge and both spare edges. In the exterior case the two largest degrees sum to 2h−1. Other pairs cannot exceed the cut budget. Cuts of size at least three up to complement, and all complemented cuts, have capacity at least 2s at h≥400. Thus the extremizers meet the specified edit radius.

## Exact checks

The following direct ledger checks the three attainers in both parity settings across several h, and compares the stated costs without floating point.
```js
const ok=(x,s)=>{if(!x)throw Error(s)}, R=n=>Array.from({length:n},(_,i)=>i), C2=x=>x*(x-1)/2;
function W(n,E){
 const a=R(n).map(()=>[]),m=R(n).map(()=>new Uint16Array(n));
 for(const [u,v]of E){a[u].push(v);a[v].push(u)}
 for(const L of a)for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){const x=L[i],y=L[j];m[x][y]++;m[y][x]++;}
 const s=E.length,U=C2(s)-a.reduce((v,L)=>v+C2(L.length),0);
 let P=0,C=0;for(const [u,v]of E)P+=(a[u].length-1)*(a[v].length-1)-m[u][v];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)C+=C2(m[i][j]);
 return s*(n-3)*(n-s-1)+2*(n-5)*U+4*(P-C);
}
let checks=0;
for(const h of [6,12,30,80,400,600]){
 const S=R(h).map(j=>[0,j+1]),s=2*h+1;
 for(const n of [2*h+1,2*h+2]){
  const B=s*(n-3)*(n-s-1)+2*(n-1)*(h+1)*(h-2);
  for(const a of [1,h+1]){
   const E=n%2?[...S,...R(h-1).map(j=>[a,a+j+1]),[a+1,a+2],[a+1,a+3]]:
                     [...S,...R(h).map(j=>[h+1,h+j+2]),[a+(a>1?1:0),a+(a>1?2:1)]];
   ok(W(n,E)===B+(n%2?4*(n-1)*(h-3):2*(n-1)*(h-2)+4*h+4),"exact witness");
   checks++;
  }
 }
}
console.log({checks});
```
