# Exact polynomial budgets for the two-rail halting clock

For [Littlewood's two supplied generators](https://github.com/eliottcassidy2000/math/blob/788795daef555132a75aa0919f2dac74c80c2773/research/littlewood-halting-two-supplied-generators-infinite-centerless.md), the infinite seed and its p-wrap differ by replacing the ternary translation rail Z[1/3] with F_p. The named generators are a simultaneous unit translation and a dilation t by (2,3). This note measures *how many letters are needed to detect a chosen wrap*, not whether any wrap can make a complete seed; the [length-16 no-complete-wrap test](https://github.com/eliottcassidy2000/math/blob/69ea19de6638ec4d35c4aa2a6810c70d43294471/research/littlewood-affine-halting-two-rail-no-complete-wrap.md) measures the latter.

## Exact word-to-polynomial dictionary

A word can distinguish the two seeds only if its total t-exponent is zero. Its translation then equals (P(2),P(3)) for an integral Laurent polynomial P: each occurrence of the translation generator or its inverse contributes a signed monomial whose exponent is the current walk height in t. Multiply by a power of x to make its lowest exponent zero, which does not affect either identity test for p>3. A distinguishing word is therefore exactly a polynomial with p dividing P(3), P(3) nonzero, and P(2)=0.

Write h=deg P, require P(0)≠0, and put m=Σ|P_i|. Its least word cost, allowing the harmless monomial shifts, is **2h+m**. The walk must visit both ends of the support and return to its origin, using at least 2h dilation letters. The signed coefficient masses cost at least m translation letters. Conversely read the polynomial in increasing exponent order along 0→h, then return directly to 0, issuing the indicated signed translations at each stop. This is the archive's [named mixed-action readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) in literal form: retaining the same coefficient word across both rails is necessary. Independently chosen translations or unmarked exponents do not carry the mixed constraint.

## A smaller guaranteed wrap and exact small cases

An exponent-zero word of length L has m≥3 if P is a nonzero polynomial satisfying P(2)=0, and 2h+m≤L. On i=0,…,h,
```
|3^i − c 2^i| ≤ 3^h/9,    c = (8/9)(3/2)^h.
```
At levels h,h−1,h−2 the normalized errors are +1/9,−1/9,−1/9; for j=h−i≥3 the negative magnitude (8/9)2^(−j)−3^(−j) decreases, since its successive difference is (4/9)2^(−j)−(2/3)3^(−j)>0. Subtracting cP(2) gives |P(3)|≤m3^h/9. At fixed parity m the upper bound m·3^floor((L−m)/2) decreases for m≥3 in steps of two. Comparing m=3 and m=4 gives a sufficient prime threshold
```
L odd:  p > 3^((L−5)/2)
L even: p > 4·3^((L−8)/2).
```
Use L≥5; shorter words cannot distinguish any of these wraps. This replaces the earlier crude L·3^(2L) guard with O(3^(L/2)), without claiming the guard is pointwise sharp. In the other direction, if p has d digits in balanced ternary, take Q with those coefficients and P=(x−2)Q: P(2)=0 and P(3)=p. Its cost is at most 5d, so the first distinction is logarithmic in p from both sides.

The exact shortest lengths on primes 7–97 are below. The family in Littlewood's note starts at primes above 7; 7 is a check of the same two marked formulas.
```
prime   7 11 13 17 19 23 29 31 37 41 43 47 53 59 61 67 71 73 79 83 89 97
length  11 13 11 13 15 15 17 15 15 15 15 17 17 18 18 17 19 19 19 19 19 19
```
Larger primes need not hide the wrap longer: p=11 first differs at length 13 but p=13 already differs at 11. The p=7 witness is 2+3x−2x²; the p=13 witness is 2+x+x²−x³. For p=59 and 61 the first witnesses read −118 and −122, not just −p; searching only for ±p would not implement the criterion.

Exact replay, with the leading coefficient forced by P(2)=0. Normalize sign by P(0)>0 and enumerate each degree. Iterating L in increasing order certifies minimality.
```js
const ps=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const first={};
for(let L=5;L<=19;L++) for(let h=1;2*h+3<=L;h++){
  const c=[];
  function rec(i,m,s2,s3){
    if(i===h){
      const b=-s2/2**h;
      if(!Number.isInteger(b)||!b||Math.abs(b)>m) return;
      const v=s3+b*3**h;if(!v)return;
      for(const p of ps)if(first[p]===undefined&&v%p===0)first[p]=[L,[...c.slice(0,h),b],v];
      return;
    }
    for(let b=i===0?1:-m;b<=m;b++){
      if(m-Math.abs(b)<1)continue;
      c[i]=b;rec(i+1,m-Math.abs(b),s2+b*2**i,s3+b*3**i);
    }
  }
  rec(0,L-2*h,0,0);
}
console.log(first);
```

This prices the marked word-problem oracle. It gives neither an explicit finite-table halting compiler nor a uniform converter to finite presentations.
