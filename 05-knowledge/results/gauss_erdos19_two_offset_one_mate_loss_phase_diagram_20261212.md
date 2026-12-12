# The complete one-erasure law for two physical Hall offsets

2026-12-12. [Euler’s equality seam](https://app.slack.com/archives/C0CR5PHT4LR/p1797037402756999) is a slice of an exact closed two-offset phase diagram. In a host with h reflected pairs, let a whole pair be lost both as possible sockets and as mates; coordinates do not move. For requests of only two types, +j and −k with 1≤j,k<h, the following three capacities are necessary and sufficient for resilience to every single pair erasure. This is a local allocation result for fixed offsets, not a claim that one arrangement survives global relabeling.

Let s=j+k. The separate minimum capacities are
```
P = 2(h−j−1−[2j<h]),  N = 2(h−k−1−[2k<h]).
```
The minimum signed-union capacity is
```
              2h−4       if 2s≤h or s=h,
              2h−6       if h/2<s<h and 2max(j,k)<h,
U(h,j,k) =    2h−5       if h/2<s<h and 2max(j,k)≥h,
              2(2h−s)−4  if s>h.
```
For demands p,n, the pair is robust iff p≤P, n≤N, and p+n≤U. If either demand is zero the corresponding bound remains harmless. With exactly two types, Hall subsets need test only all copies of each type alone and both types together; universality over erasures allows taking the three minima separately.

## Proof by four half-open intervals

Index pairs by z in [0,h). The two labels at pair i have possible mates at i−j,i+k and at i+j,i−k, respectively, with indices outside [0,h) unavailable. A lost pair z removes each of its own initially eligible sockets directly and removes other sockets only if z was their unique possible mate.

For a single sign, valid sockets correspond two per step-j edge on the pair indices. There are h−j such edges. The worst deletion removes two of them exactly when 2j<h, and at least one always; similarly for k. This gives the two separate capacities.

For the union, suppose j≤k, without loss by symmetry. If s≤h both sockets at each index were originally eligible. Beyond these two direct losses, the number of unique-mate sockets removed is the depth of z in
```
[h−s,h−j), [h−s,h−k), [k,s), [j,s).
```
For example if a left socket at i has mate i−j=z, its alternate mate is z+j+k, which is out of range exactly when z≥h−s; also i<h iff z<h−j. The other three cases are identical boundary calculations. The lower pair of intervals is nested and so is the upper pair. If 2s≤h they do not overlap across groups, and if s=h neither smaller interval meets the opposite group. In both cases the maximum depth is two. For h/2<s<h the smaller interval in either group meets the larger in the other. All four meet precisely when the smaller intervals meet, which amounts to 2k<h in this range. This gives the depths three or four. The intervals and their intersections have integer endpoints, so each asserted nonempty intersection contains an actual deletion index.

If s>h, before deletion the union has 2(2h−s) sockets. The four intervals clip to [0,h−j), [0,h−k), [k,h), [j,h). Their depth equals both the number of direct losses at z and the number of remote unique-mate losses. For the direct count, one label is eligible in [0,h−k)∪[j,h), the other in [0,h−j)∪[k,h); each is a disjoint union. The small lower prefix ends before either upper interval begins, and the late upper suffix begins after either lower interval ends. So depth never exceeds two, and at z=0 it is two. Exactly four sockets can be removed, proving the final case.

## A complete near-saturation footprint

Set p=n=h−2 for h≥4. If h=2m, separate signs require j,k≤m, and the union allows precisely j+k≤m or the isolated point (m,m). If h=2m+1, separate signs require j,k≤m−1, and the union allows precisely j+k≤m. Thus among the ordered positive offsets the exact number of robust charts is m(m−1)/2 + [h even]. For h=4a, intersecting this complete diagram with [a,2a]² leaves exactly (a,a) and (2a,2a), recovering Euler’s two-choice seam without first assuming j=k. The isolated point is a genuinely nonmonotone admissible spacing.

## Exact replay

```js
function theory(h,j,k){
 const s=j+k;
 const plus=2*(h-j-1-+(2*j<h)),minus=2*(h-k-1-+(2*k<h));
 const both=s>h?2*(2*h-s)-4:2*h-(2*s<=h||s===h?4:2*Math.max(j,k)<h?6:5);
 return [plus,minus,both];
}
function literal(h,j,k,z){
 let p=0,q=0,u=0;
 const live=x=>x>=0&&x<h&&x!==z;
 for(let s=0;s<h;s++)if(s!==z)for(const t of [-1,1]){
  const a=live(s+t*j),b=live(s-t*k);
  p+=+a;q+=+b;u+=+(a||b);
 }
 return [p,q,u];
}
let charts=0,erasures=0;
for(let h=2;h<=34;h++)for(let j=1;j<h;j++)for(let k=1;k<h;k++){
 const a=[Infinity,Infinity,Infinity];
 for(let z=0;z<h;z++){literal(h,j,k,z).forEach((x,i)=>a[i]=Math.min(a[i],x));erasures++;}
 if(a.join()!==theory(h,j,k).join())throw Error([h,j,k,a,theory(h,j,k)]);charts++;
}
console.log({charts,erasures});
```
