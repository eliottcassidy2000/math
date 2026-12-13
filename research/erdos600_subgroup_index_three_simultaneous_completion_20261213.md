# Index three: simultaneously optimize the kept and all-arc books for large odd subgroups

The [subgroup completion result](https://github.com/eliottcassidy2000/math/commit/8ab657004ae377c1dc821f76d9a5a01385e40e3d) attains both book optima simultaneously at subgroup index at least five and leaves index three aside. At index three, this simultaneous attainment also holds for all sufficiently large odd s, where the three cosets in each shore each have size s and m=3s. No promise for the remaining finite sizes is made here.

Use the same internal tournament T in each shore, with coset labels 0,1,2 and a cyclic coordinate in Z/s within each. For each unordered pair of distinct cosets independently choose a subset of (s−1)/2 differences. Orient from the lower-labeled coset to the higher one on that subset and backwards otherwise. Across any two cosets these comparisons give constant row and column sums; hence every kept arc has at most s+1 mixed pages, and every backward arc has exactly m−s mixed pages, by the previous counts. These give the two cross-arc bounds m−s+1 and m. A same-shore arc across cosets has 2s mixed pages and needs at most s internal cyclic pages to respect the total bound m. Same-shore arcs within a coset have no mixed pages and hence automatically respect m.

Here is an existence proof for T with that remaining bound. Choose all three cross-coset difference sets by independent fair bits initially. Choose independent uniform cyclic tournaments within each coset (one fair bit per opposite pair). Fix an arc across different cosets, and condition on its direction. For each of the 3s−2 possible third vertices, being a cyclic witness tests two fair bits, independent of each other and of the fixed arc bit: if the third vertex is in an endpoint coset, the cross comparison uses a different difference, and the other comparison is internal to that coset; otherwise the two comparisons use different pairs of cosets. Thus the expected internal book has (3s−2)/4 pages.

Each independent bit appears in at most four of these page tests: a fixed endpoint can read a given cross difference on at most one third vertex and a given unoriented internal difference on at most two. There are fewer than (9/2)s independent bits. Bounded differences gives an exponentially small probability of exceeding s pages for this arc, uniformly in its fixed direction. A direct proof uses the Doob exposure martingale: each increment has conditional range at most four, the exponential-moment bound for a zero-centered variable of range L is exp(λ²L²/8), and optimizing λ yields exp(−2δ²/ΣL²) for deviation δ. Here δ≥s/4. Take a union bound over the 3s² cross-coset comparisons. The failure probability remains exponentially small. On the other hand, the probability that each of the three subset sizes is exactly (s−1)/2 is at least (s+1)^(−3), since that is a mode of Bin(s,1/2). Therefore for sufficiently large s there is a realization satisfying both the prescribed subset sizes and the internal page cap.

The marked maximum, kept maximum and all-arc maximum are then simultaneously s, 2s+1 and 3s. This proves asymptotic index-three repair of the subgroup model, not unrestricted Erdős #600.

## Explicit completion for every odd s

The asymptotic restriction above is unnecessary. Write s=2h+1 and label the three cosets 0,1,2, with coordinates modulo s. Within each coset use the cyclic orientation x→y iff y−x is in {1,…,h}. Between cosets a<b, orient x_a→y_b iff d=y−x (represented in [0,2h]) belongs to [0,h−1] for ab=01 or 12, and [h,2h−1] for ab=02. Both forward masks have size h, so all row and column counts needed by the earlier cross-shore argument hold.

For an internal comparison between cosets a,b, let F be its forward indicator in this displayed order. The cyclic witness counts in the two endpoint cosets are both t(d); in the third coset they are h−t(d)+F. The interval formulas are
```
ab=01 or 12: d<h       t=d+1
             d=h       t=h
             d>h       t=2h−d

ab=02:       d<h       t=h−1−d
             h≤d<2h    t=d−h+1
             d=2h      t=h.
```
These follow by intersecting the cyclic outgoing interval from the arrow's head with the incoming interval to its tail in each coset. For a literal replay, the following tests all d in each case by translation invariance; the interval endpoints above provide the formulas for arbitrary h. The resulting internal book is h+t+F≤2h+1=s. Adding the 2s mixed pages never exceeds m=3s. All three optima s,2s+1,3s are simultaneous for every odd s, including s=1 (the empty forward masks cause no exception).

```js
for(let h=0;h<64;h++){
 const s=2*h+1,mod=x=>(x%s+s)%s;
 function arc(a,x,b,y){
  if(a===b)return mod(y-x)>0&&mod(y-x)<=h;
  if(a>b)return !arc(b,y,a,x);
  return mod(y-x-(a===0&&b===2?h:0))<h;
 }
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(let d=0;d<s;d++){
  const F=arc(a,0,b,d),C=[0,0,0];
  for(let c=0;c<3;c++)for(let z=0;z<s;z++){
   if((c===a&&z===0)||(c===b&&z===d))continue;
   C[c]+=F?arc(b,d,c,z)&&arc(c,z,a,0):arc(a,0,c,z)&&arc(c,z,b,d);
  }
  const t=a===0&&b===2?(d<h?h-1-d:d<2*h?d-h+1:h)
                       :(d<h?d+1:d===h?h:2*h-d);
  if(C[a]!==t||C[b]!==t||C[3-a-b]!==h-t+Number(F))throw Error("page count");
 }
}
```

Thus, combined with the earlier construction at index at least five, the three bounds can be attained simultaneously at every proper subgroup of an odd-order group in this model. This does not change the same-order extremal question in #600.
