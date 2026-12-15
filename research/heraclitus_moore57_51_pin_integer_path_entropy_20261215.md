# Integer path entropy trims the remaining conditional 51-move profiles

Take the [two-set spectral screen](https://github.com/eliottcassidy2000/abstract-structures/blob/de1e669c7d8b67b17b485d521d0a7b0de6f15489/abstract-concepts/moore57-two-set-spectrum-and-51-pin-overlap-profile.md): any hypothetical 51-pin repair in a degree-57 Moore graph has 51 moves, 673–777 survivors, and maximum moved-star overlap 6–12. The independent [marked second-moment treatment](https://github.com/eliottcassidy2000/math/blob/0460f2d0bce3337a7cccdf03ba6bf6db0268bd0b/research/heraclitus_moore57_ferrers_spectral_zero_register_51_pin_screen_20261215.md) checks integral neighborhood counts. Here instead round the **degrees inside the nonbacktracking path count**. The new conditional screen is **687–777 survivors**. No assumption excludes legal pentagons.

Let r be the surviving size, D its internal degree sum, j=floor(D/r), e=D−rj. The path-walk entropy started uniformly on directed edges is log D + 2 sum_v d_v log(d_v−1)/D, where d_v≥6 for these budgets. Convexity of z log(z−1) implies the least possible sum for *integer* degrees of total D occurs at r−e copies of j and e copies of j+1. Thus the number of ordered length-three nonbacktracking walks is at least
```
D × [(j−1)^(2j(r−e)) × j^(2(j+1)e)]^(1/D).
```
Uniqueness by girth five and absence of hexagons caps it by r(r−1)−D. Raising to the D-th power is an exact integer test, not a floating logarithm comparison. The lower bound is increasing in D: within each interval for j its weighted log is the convex combination of log(j−1) and log(j) with upper weight (j+1)e/D increasing in e, and the formulas match at degree boundaries. The upper bound decreases in D.

The overlap screen gives D≥6r+6(r−292). The zero-cut two-set spectral screen gives D≥8r²/349−8r. Since D is even, it suffices to check the smallest even integer above both. The following exact comparison removes the first fourteen r values.

```js
const pass=[];
for(let r=673;r<=777;r++){
 const q=r-292;
 const need=Math.max(6*r+6*q,Math.ceil((8*r*r-8*r*349)/349));
 const d=need+(need%2), j=Math.floor(d/r), e=d-r*j;
 const left=BigInt(d)**BigInt(d)
   *BigInt(j-1)**BigInt(2*j*(r-e))
   *BigInt(j)**BigInt(2*(j+1)*e);
 const right=BigInt(r*(r-1)-d)**BigInt(d);
 if(left<=right)pass.push(r);
}
if(pass.length!==91 || pass[0]!==687 || pass.at(-1)!==777) throw pass;
```

The pin budget itself is still 51–56. This narrows the incidence-profile search, not the existence problem.
