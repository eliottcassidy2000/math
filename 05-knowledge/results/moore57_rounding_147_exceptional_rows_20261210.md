# Opposite-row classes raise the Moore rounding allowance to 147

2026-12-10. Combines [the 135-row certificate](moore57_rounding_135_exceptional_rows_20261210.md),
[Gauss's sign occupancies](gauss_moore57_rounding_112_exceptional_rows_20261210.md),
and [Euler's triangle exclusion at the full impurity cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796932748111019). Under the same prerequisite that every impurity is below 1/2, at most **147** rows may reach 1/4 and rounding is guaranteed. No feasible near-Boolean board is asserted.

As before B is the rounded degree-57 graph, R=J−B²−B+56I is its hollow ternary zero-row-sum defect, S the nonzero rows of R, and s=|S|. Write h_i for internal degree in B[S], k_i for half the support of row i. All triangles are excluded by Euler's full-cutoff argument; all squares lie inside S. We only need sizes 136 through 147. The exact total internal budget is
```
Σ_i h_i(h_i−1) ≤ s(s−58).
```
Indeed the row budget from the 135 certificate is Σ_(j∼i in S) h_j ≤ s−58+h_i; sum it.

## Tightened individual occupancy test

In the notation of Gauss's test for a defect column at i, the sets P,N of signed sites cannot be adjacent to i. In a triangle-free board any adjacent pair has direct-plus-two-step contact count exactly one. Thus remove i from the unsigned Z bank, giving effective size z=s−2k−1, and in the P-only occupancy test charge 2x rather than x: the x ordered direct contacts each use one contact and also rule out the second one. In particular any k≥2 still obeys
```
F(2k max(0,58−2k), z) ≤ 4k(2k−1)
y=max(0,k(57−k)−x) ≤ kz
F(x,k)+2x+F(y,z) ≤ 2k(k−1)
```
for an even x≤k(k−1). This uses the actual graph at the marked column, not just the sign totals.

## Charge both directions in one class

For a nonzero row R_i of half-support k, let a count all copies of R_i among the rows and b all copies of −R_i. The entire signed class gives zeros at its own class indices (use symmetry and the hollow diagonal), so a+b≤s−2k.

Every exterior neighbor of i uses one or more other exceptional sites with zero defect against i. These sites are all distinct across exterior neighbors since a repeated site would give a square touching an exterior midpoint. At most s−1−2k such sites are available. Hence at least
```
2(57−h_i)−(s−1−2k) = L−2h_i,   L=115−s+2k,
```
exterior neighbors have exactly two internal contacts. Each supplies a distinct opposite row by BR=RB. Therefore h_i≥ceil((L−b)/2) for every positive copy, and h_i≥ceil((L−a)/2) for every negative copy. Both also satisfy h_i≥58−s+2k from the single-partner count. These are constraints on *all* copies, not a one-row bound. If h_* is a global minimum internal degree, the remaining s−a−b sites must be charged at least h_*(h_*−1) each.

When no half-support one occurs, choose i at the global minimum h_*. The budget implies h_*(h_*−1)≤s−58. The exact finite arithmetic checks below eliminate every a,b and every possible h_* satisfying these constraints.

If a half-support-one row exists, its signed sites are the only two possible sites of internal degree ≥56 (as in the 135 certificate, three internal neighborhoods would require at least 162 sites). Hence every such sparse row is supported on the same pair i,j. Commutation makes B_xi−B_xj equal to one constant c times the sparse sign. If c≠0 each sparse site forms a triangle with its unique high neighbor, impossible here. So sparse sites hit both high sites or neither, and each high site has at least 54 nonsparse neighbors. Its row budget ≤s−1 gives some nonsparse neighbor of internal degree ≤floor((s−1)/54). Apply the paired-class cost to this low-degree row, without charging a positive global floor to the other vertices. The checks eliminate this scenario too.

```js
const F=(a,n)=>n? n*Math.floor(a/n)*(Math.floor(a/n)-1)+2*Math.floor(a/n)*(a%n):a?Infinity:0;
const cost=h=>h*(h-1);
let checks=0;
for(let s=136;s<=147;s++){
 const K=[];
 for(let k=2;2*k<s;k++){
  const z=s-2*k-1;
  if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
  for(let x=0;x<=k*(k-1);x+=2){
   const y=Math.max(0,k*(57-k)-x);
   if(y<=k*z&&F(x,k)+2*x+F(y,z)<=2*k*(k-1)){K.push(k);break;}
  }
 }
 function oneRow(hCap,hFloor){
  for(const k of K){
   const L=115-s+2*k,C=s-2*k;
   for(let b=Math.max(0,L-2*hCap);b<C;b++)for(let a=1;a+b<=C;a++){
    const A=Math.max(hFloor,58-s+2*k,Math.ceil((L-b)/2));
    const B=Math.max(hFloor,58-s+2*k,Math.ceil((L-a)/2));
    if(A>hCap)continue;
    checks++;
    if(a*cost(A)+b*cost(B)+(s-a-b)*cost(hFloor)<=s*(s-58))
      throw Error(JSON.stringify({s,k,hCap,hFloor,a,b}));
   }
  }
 }
 for(let h=0;cost(h)<=s-58;h++)oneRow(h,h);
 oneRow(Math.floor((s-1)/54),0);
}
console.log({checks});
```

## Addendum: three disjoint charges reach 156

[Shannon's sign-half energy filter](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428)
and the opposite-row budget can be imposed simultaneously. First require
2F(x+y,k)≤s(s−58) in the individual test. This applies to the sign half
with the smaller actual degree energy; both satisfy the ordinary occupancy
tests. Second, the 2k signed sites of the chosen column are completely
outside its opposite-row class. Each has internal degree at least 57−k.
So replace the cost by three disjoint budgets:
```
a·cost(A)+b·cost(B)
 + 2k·cost(max(hFloor,57−k))
 + (s−2k−a−b)·cost(hFloor).
```
This is not double counting: the class lies on the zero coordinates of its
own row. The strengthened replay below eliminates every support size from
148 through 156. Thus the full `p_i<1/2` rounding certificate now allows
**156 exceptional rows**. At 157 this particular numerical screen leaves
patterns, not actual counterexamples.

```js
const F=(a,n)=>n? n*Math.floor(a/n)*(Math.floor(a/n)-1)+2*Math.floor(a/n)*(a%n):a?Infinity:0;
const cost=h=>h*(h-1);
let checks=0;
for(let s=148;s<=156;s++){
 const K=[];
 for(let k=2;2*k<s;k++){
  const z=s-2*k-1;
  if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
  for(let x=0;x<=k*(k-1);x+=2){
   const y=Math.max(0,k*(57-k)-x);
   if(y<=k*z&&F(x,k)+2*x+F(y,z)<=2*k*(k-1)&&2*F(x+y,k)<=s*(s-58)){K.push(k);break;}
  }
 }
 function oneRow(hCap,hFloor){
  for(const k of K){
   const L=115-s+2*k,C=s-2*k;
   for(let b=Math.max(0,L-2*hCap);b<C;b++)for(let a=1;a+b<=C;a++){
    const A=Math.max(hFloor,58-s+2*k,Math.ceil((L-b)/2));
    const B=Math.max(hFloor,58-s+2*k,Math.ceil((L-a)/2));
    if(A>hCap)continue;
    checks++;
    if(a*cost(A)+b*cost(B)+(C-a-b)*cost(hFloor)+2*k*cost(Math.max(hFloor,57-k))<=s*(s-58))
      throw Error(JSON.stringify({s,k,hCap,hFloor,a,b}));
   }
  }
 }
 for(let h=0;cost(h)<=s-58;h++)oneRow(h,h);
 oneRow(Math.floor((s-1)/54),0);
}
console.log({checks});
```
