# The Gilbreath defect guard grows slower than Fibonacci, but can grow exponentially

Use the [two-rail marked update](https://github.com/eliottcassidy2000/math/blob/a66c17861705d6d2f382dc0f0e95ec0bb4b192b8/research/gilbreath_two_rail_fold_exact_defect_and_guarded_linearization_20261214.md) around an extreme tape. While the rails follow Pascal XOR, equal parent rails take the absolute difference of nonnegative inward defects, and opposite rails add them. Normalize the initial defects to at most one. Let V_t be the worst maximum defect among all such tapes through depth t. Then
```
V₀≤1, V₁≤2, V₂≤3,   V_t≤V_(t−1)+V_(t−3) for t≥3.
```
This is the Narayana-cows recurrence upper bound, with exponential base the positive root of x³=x²+1 (about 1.46557). There is an explicit **period-seven** extreme tape and a defect direction whose maximum grows with exponential base at least 1.33075. Hence a universal guard cannot in general have merely polynomial loss with depth. These bounds do not identify the optimal exponential base, or the frontier of the actual prime-gap array.

## Cancel the shared middle defect two levels at a time

A rail-zero grandchild means its two extreme grandparents have equal rails. If the middle rail differs, both first-step defects are sums and the grandchild defect is |(x+y)−(y+z)|=|x−z|. If all three rails agree, the defect is ||x−y|−|y−z||≤|x−z| by the reverse triangle inequality. Therefore every rail-zero cell at depth t≥2 is bounded by V_(t−2), not merely by V_(t−1). A rail-one cell has exactly one zero-rail parent, so at depth t≥3 its sum is bounded by V_(t−1)+V_(t−3). The maximum over the whole horizon obeys the same recursion, since the right-hand side is at least V_(t−1). Comparing by induction with the scalar recurrence proves the upper bound. In terms of the original cap M, the uniform no-reflection radius through depth t is at least M/(2 U_t) for this Narayana envelope U_t. The argument retains the [marked shared seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): charging the two appearances of the middle defect separately would lose the cancellation.

## An exponential direction on seven sites

Take the cyclic rail word 1110100. In three XOR steps it becomes its left shift by one. Choose signs for the equal-rail differences in the three successive rows using the stencils below (1 adds, 2 takes left minus right, 3 takes right minus left):
```
2211121
2133111
1131331
```
After shifting back to align the rail word, the linear return is the following matrix:
```
3 -3 1 0 0 0 1
1 -1 1 1 0 0 0
0 1 -1 1 1 0 0
0 0 1 -1 -1 1 0
0 0 0 -1 1 3 -1
1 0 0 0 -1 -1 1
1 -1 0 0 0 -1 1
```
Put χ(x)=x⁷−x⁶−4x⁵+3x⁴−4x³+2x²+3x. It has a real root λ in (2.356654,2.356655) by evaluating the endpoints. The polynomial vector v in the replay satisfies (M−xI)v(x)=−χ(x)e₀ identically. Every slot of v is positive on that whole interval, and each stencil's signed branch is strictly positive there. These are exact rational interval checks in the replay, so no numerical eigenvector assumption is used. Normalize v(λ) so its largest entry is one. One three-step return multiplies it by λ after the shift; positive scaling and translation preserve the same branch on every return. Thus at depth 3j the largest defect is λ^j and the exponential rate is λ^(1/3)≈1.3307567. A cyclic run is also an infinite periodic tape, and its finite dependency cones give the same lower bounds at each finite horizon. This is a guarded defect prediction; after its guard overflows the physical tape must use the midpoint reflection as usual.

```javascript
const M=[[3,-3,1,0,0,0,1],[1,-1,1,1,0,0,0],[0,1,-1,1,1,0,0],[0,0,1,-1,-1,1,0],[0,0,0,-1,1,3,-1],[1,0,0,0,-1,-1,1],[1,-1,0,0,0,-1,1]];
const chi=[1,-1,-4,3,-4,2,3,0];
const v=[[1,2,0,2,0,-4,3],[0,1,1,1,4,-6,3],[0,0,1,3,4,-7,3],[0,0,1,0,-6,8,-3],[0,0,2,6,-1,-6,3],[0,1,2,-3,-3,6,-3],[0,1,1,-2,2,1,-3]];
const signs=["2211121","2133111","1131331"];
const D=1000000n,L=2356654n,H=2356655n;
const bound=(P,L,H)=>{
 let a=0n,b=0n,d=1n;
 for(const c of P){
  const z=[a*L,a*H,b*L,b*H].sort((x,y)=>x<y?-1:x>y?1:0);
  d*=D;a=z[0]+BigInt(c)*d;b=z[3]+BigInt(c)*d;
 }
 return [a,b,d];
};
if(bound(chi,L,L)[0]*bound(chi,H,H)[0]>=0)throw Error("root bracket");
for(let i=0;i<7;i++)for(let j=0;j<8;j++){
 const a=j?M[i].reduce((s,c,l)=>s+c*v[l][j-1],0):0;
 const b=j<7?v[i][j]:0;
 if(a-b!==(i===0?-chi[j]:0))throw Error("eigenvector identity");
}
if(v.some(p=>bound(p,L,H)[0]<=0))throw Error("initial positivity");
let b=[1,1,1,0,1,0,0], x=v;
for(const S of signs){
 const n=b.map((e,i)=>e^b[(i+1)%7]);
 if(n.some((e,i)=>e!==+(S[i]==="1")))throw Error("rail phase");
 x=x.map((p,i)=>{
  const z=x[(i+1)%7], t=S[i];
  const r=p.map((c,j)=>t==="1"?c+z[j]:t==="2"?c-z[j]:z[j]-c);
  if(bound(r,L,H)[0]<=0)throw Error("invalid branch");
  return r;
 });
 b=n;
}
if(b.join("")!=="1101001")throw Error("return shift");
for(let i=0;i<7;i++){
 const r=x[(i+6)%7];
 if(r.some((c,j)=>c!==M[i].reduce((s,d,l)=>s+d*v[l][j],0)))throw Error("return matrix");
}
```
