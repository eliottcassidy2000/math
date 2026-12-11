# Four checks already break linear omission packing: the Fano example

**Proved in the separated binary report model.** The [three-check budget](nemenyi_tetrahedral_three_binary_checks_majority_parity_budget_20261211.md) relied on the maximum omission packing being exactly Kt when every palette had capacity t. Four checks suffice to break this homogeneity. In a seven-palette example, capacity one packs just one omission, capacity two packs four, and for every t=3k+r, r=0,1,2, the exact packing is

    P(t) = 7k + [0,1,4]_r.

The fractional optimum is 7t/3 and the integral hitting cost is 3t. The same construction in larger binary projective spaces gives an exact capacity-one parity gap between even and odd ranks. This concerns fixed masks, not adaptive lie repair or the existence of compatible arithmetic guard layers.

## Literal four-check example

Index palettes by the seven nonzero s∈F₂³. The column for s is (1,s)∈F₂⁴, and the marked all-ones syndrome is h=(1,0) (the seven nonzero triples XOR to zero). The columns have rank four: a linear functional constant on all nonzero s must be zero unless it comes from the constant first coordinate, and then it cannot vanish on them. An omission must have odd cardinality and XOR sum zero in the s coordinates. A minimal omission has independent syndrome columns, hence size at most four, and cannot be a singleton. Therefore it is exactly a three-point line {a,b,a+b} of the Fano plane.

Giving every line weight t/3 is feasible because every point is on three lines. No fractional packing exceeds 7t/3 by counting incidences. With capacity t=3k take all seven lines k times. For t=3k+1 add any one line. For t=3k+2 add the four lines not through a marked point: every other point is on two of those four. This attains the rounded fractional bound except possibly when t=3k+1, for which the rounded value is 7k+2.

Suppose that value were attained. Then the degrees of the seven points would be exactly t except for one point V with degree t−1, because total capacity exceeds three times the putative line count by one. For a fixed line L, summing the point degrees along L counts each other line once and each copy of L three times, since two distinct lines meet once. Consequently

    2 · multiplicity(L) = sum of degrees on L − (7k+2)
                         = 2k+1 − 1_(V∈L).

For any line not through V the right side is odd. This excludes the rounded value and proves the formula at every capacity. A hitting set has at least three points because two points meet only five of the seven lines; any one whole line meets all the others. So its minimum uniform cost is 3t.

The fixed-report budget follows by taking the smallest t with P(t)−t≥d, then m=d+t. In this example it is d+ceil(d/2)+ceil(d/4), agreeing with the [rank-three simplex contact law](nemenyi_tetrahedral_simplex_report_budget_griesmer_20261211.md). The new fact is the nonlinear capacity packing and the exact periodic defect before converting back to reports; using K=P(1)=1 would incorrectly predict that no positive report distance is possible.

## What persists in any binary projective rank

Use the same columns (1,s) for all N=2^r−1 nonzero s∈F₂^r, r≥2. Minimal omissions are inclusion-minimal odd zero-XOR sets; their smallest size is three, and all projective lines are omissions. Hence the fractional uniform optimum is Nt/3: give equal weights to all projective lines so their point loads are t, and count incidences for the upper bound.

The smallest hitting set has 2^(r−1)−1 points. Its complement cannot contain a line. If S is any nonempty line-free set and x∈S, then S and x+S are disjoint (an intersection would give a line, with 0 excluded). Thus |S|≤2^(r−1). Conversely choose S to be the affine coset where a nonzero linear functional is 1. No odd subset of S can have XOR zero, so its complement meets not just the lines but every omission. This proves the exact hitting cost, uniform t times that number.

At capacity one the optimum is N/3 for even r and (N−4)/3 for odd r. The only candidate one above the odd formula would have to consist entirely of lines and leave exactly one point uncovered: a non-line omission has at least five points and would already exceed the capacity. But the XOR of all nonzero points is zero and every removed line has XOR zero, so one uncovered nonzero point is impossible. To attain both bounds, at r=2 take the unique line, and at r=3 take one line and leave four points. To increase rank by two, write V=W⊕F₂², preserving the old packing in W. Identify W with a binary field and choose a linear map T such that T and I+T are invertible, e.g. multiplication by a field element other than 0 or 1. For each x∈W use the line

    (x,10),  (Tx,01),  ((I+T)x,11).

These lines partition all points outside W, so the exact old deficit is inherited. This makes the odd-versus-even effect a recursion on actual projective contacts, not an extrapolation from the Fano plane.

## Replay

Recursive packing checks 13,349 Fano capacity states through t=6; the uniform counts are 0,1,4,7,8,11,14. Construct and verify 2,719 disjoint projective lines across ranks 2 through 12.

```js
function lines(r){
 const n=2**r-1,L=[];
 for(let x=1;x<=n;x++)for(let y=x+1;y<=n;y++)if((x^y)>y)L.push([x,y,x^y]);
 return L;
}
const L=lines(3),memo=new Map();
function best(cap){
 const k=cap.join(",");if(memo.has(k))return memo.get(k);
 let b=0;
 for(const R of L)if(R.every(i=>cap[i-1])){
  const t=cap.slice();for(const i of R)t[i-1]--;b=Math.max(b,1+best(t));
 }
 memo.set(k,b);return b;
}
const values=[];
for(let t=0;t<=6;t++){
 const b=best(Array(7).fill(t)),want=7*Math.floor(t/3)+[0,1,4][t%3];
 if(b!==want)throw Error([t,b,want]);values.push(b);
}
function linear(x,k){
 // Multiplication by a nontrivial field element can be replaced
 // by block diagonal matrices with companion blocks of degree 2 or 3.
 let y=0,i=0;
 if(k%2){const z=x&7;y=(z<<1&7)^((z&4)?3:0);i=3;}
 for(;i<k;i+=2){const z=(x>>i)&3;y|=(((z<<1)&3)^((z&2)?3:0))<<i}
 return y;
}
function spread(r){
 if(r===2||r===3)return [[1,2,3]];
 const W=2**(r-2),ans=spread(r-2);
 for(let x=0;x<W;x++){const y=linear(x,r-2);ans.push([W+x,2*W+y,3*W+(x^y)]);}
 return ans;
}
let packed=0;
for(let r=2;r<=12;r++){
 const A=spread(r),seen=new Set();
 for(const [a,b,c] of A){
  if((a^b^c)!==0||[a,b,c].some(v=>seen.has(v)||v<1||v>=2**r))throw Error([r,a,b,c]);
  [a,b,c].forEach(v=>seen.add(v));
 }
 if(seen.size!==2**r-1-(r%2?4:0))throw Error("size");
 packed+=A.length;
}
console.log({values,states:memo.size,packed});
```
