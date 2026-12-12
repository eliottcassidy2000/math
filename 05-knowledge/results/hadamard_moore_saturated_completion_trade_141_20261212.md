# Two saturated completions must replace at least 141 pairs

Conditional on a degree-57 Moore exterior D with two different saturated completions, they disagree on **at least 141 of the 225 matched pairs**. The bound concerns completions of an identical labeled outside graph, not induced matchings in a fixed completed Moore graph. It improves the earlier signed-column lower bound by using the binary unsigned pair supports and their orthogonal frame simultaneously.

## Distinct endpoint supports meet in at most nine

By the [inverse packing criterion](https://github.com/eliottcassidy2000/math/commit/dd32f8ad8643f32f6a446fac957a76cd458b92ff), an endpoint support S is a distance-three packing of 56 exterior vertices, and the complement of its disjoint closed neighborhoods is another such packing. Its mate is unique.

For distinct supports S,T, choose x in S\T. Its closed 49-vertex neighborhood meets the packing left uncovered by T in at most one vertex (its own diameter is at most two). The closed neighborhoods of T∩S cannot touch it. Therefore the closed neighborhoods of the |T\S| replacement vertices cover at least 48 of those 49 vertices. Each replacement covers at most one, except a replacement adjacent to x can cover two. At most one is adjacent to x, by the distance-three packing property of T. Thus |T\S|≥47, or |S∩T|≤9.

## Transport in the unsigned frame

Let N,N' be the two binary matrices of paired supports (the sum of the two endpoint-support vectors in a pair). Both have Gram 108I+4J and span the same constants and −2 eigenspace, so N'=N R, with R orthogonal and fixing the all-ones vector. Reorder the common pairs and remove their identity block; call the trade width k. For any new pair, its coefficient column r of length k has sum and squared norm both one. Its intersection c_i with old pair i is
  
  c_i = 4 + 108 r_i.
  
After shared pairs are removed, all individual endpoint supports across the two completions are distinct, since an endpoint determines its mate. Thus c_i≤4·9=36. Also c_i is even: the old signed difference is in ker D, orthogonal to the new paired support, so half of their support intersection lies on each old endpoint. In particular −1/27≤r_i≤8/27.

Choose an old pair i where r_i=a=max r, and put t=27a. The coefficient bounds imply (r_j+1/27)(a−r_j)≥0 for each j. Summing gives k≥756/t−27. Since k≤225, t≥3; since c_i=4+4t is even, t is one of the eleven half-integers from 3 to 8.

## Binary rows give the other bound

Among the 112 rows of old support i, exactly c_i read 1 in the new support and the remaining 112−c_i read zero. A zero row must cancel the positive coefficient a, so it needs at least ceil(t) negative coefficients from the other old supports. A one row needs at least ceil(1/a)=ceil(27/t) positive coefficients, counting a itself. Each other old pair meets the maximizing support in exactly four rows. Summing these two requirements separately therefore gives
  
  k ≥ 1 + ceil((27−t) ceil(t)) + ceil((1+t)(ceil(27/t)−1)).
  
The 1 counts the maximizing pair, with the other terms charging disjoint sign classes. Take the stronger of the norm and binary-row bounds for each possible t; the minimum is 141 at t=5. This does not assert that a 141-pair trade exists.


```js
let best=Infinity;for(let u=6;u<=16;u++){
 const norm=Math.ceil(1512/u)-27;
 const neg=Math.ceil((54-u)*Math.ceil(u/2)/2);
 const pos=Math.ceil((2+u)*(Math.ceil(54/u)-1)/2);
 const k=Math.max(norm,1+neg+pos);best=Math.min(best,k);
 console.log(u/2,norm,1+neg+pos,k);
}
if(best!==141)throw Error('bound');
```
