# Four whole-lane erasures: a 30-lane construction and a minimum-weight obstruction

After the [sharp 20-lane result for three erasures](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-exact-twenty-lanes.md), the next problem has unrestricted bounds 21–30. The lower bound improves to 25 if all nine named rows have minimum weight.

**Lower bound.** The ambient code needs distance five, and every nonzero word other than a CM row must have at least five sites *outside* that row. A word of weight five would thus meet each named row either in all five sites or none (the matching row itself is allowed). Its five lane columns would coincide, contradicting distinct lanes. Hence every row weighs at least six. If all named rows have the minimum weight six, their pairwise overlap is at most one. For lane degrees d let n_d be the multiplicities; write O for the number of odd-degree lanes. The exact necessary constraints are:
    
    sum n_d = n, sum d n_d = 54,
    sum binom(d,2)n_d <= 36,
    sum_(d odd)d n_d <= 9(O-5).

The last line applies the named tests to the XOR of the nine rows. The below census rules out all n<=24 in this family and leaves only the 25-lane degree histograms (2,17,6) and (3,15,7). For an unrestricted lower bound one may use the proven three-erasure minimum: deleting a lane gives a three-erasure bank, so n>=21.

**Upper bound (30; sharp for simple graph-cut models).** Use the complement of the ten-vertex Möbius ladder (a 10-cycle plus opposite pairs). It is six-regular with 30 edges. Pick a root, and take the nine other vertex stars as row supports. A named projection removes one vertex and its incident edges, leaving a simple graph on nine vertices of minimum degree five. Every cut with smaller side s<=4 crosses at least s(6-s)>=5 edges. In the full graph the analogous bound is s(7-s)>=6 for s<=5. Thus all requisite distances hold. Conversely, in any simple ten-vertex cut bank surviving four erasures, every vertex has a nonroot neighbor by the ambient distance test, so deleting that neighbor forces its original degree to be at least six. Thus 30 is sharp within this model.

```js
function check(n){
 const out=[];
 function go(d,left,s,p,o,w,a){
  if(!left){if(s===54&&w<=9*(o-5))out.push(a);return;}
  if(d>9)return;
  for(let x=0;x<=left;x++){let z=p+x*d*(d-1)/2;if(z<=36)go(d+1,left-x,s+x*d,z,o+(d%2?x:0),w+(d%2?d*x:0),[...a,x]);}
 }
 go(1,n,0,0,0,0,[]);return out;
}
for(let n=1;n<=24;n++)if(check(n).length)throw Error(n);
if(JSON.stringify(check(25))!==JSON.stringify([[2,17,6],[3,15,7]]))throw Error("25");
```

These statements concern the finite trace-bank erasure model, not a finite rank test.
