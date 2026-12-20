# A single cut controls the floor/cap surcharge, and the surcharge is unbounded

In the [two-sided single-omission book host](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md), shore A has a vertices, each omitting one neighbor in each of the other two shores of sizes b,c. The B×C host is complete. Let K₀ be the optimal host-page cap without a floor and m_max the optimal floor without a cap. This gives the **whole joint frontier** using one additional number. It is a reference #600/#1033 host model, not a result for unrestricted graphs.

Put u=floor(a/b), v=floor(a/c), r=a mod b, s=a mod c, L=b−r, R=c−s, and û=u+1_(r>0), ṽ=v+1_(s>0). For every integer 0≤m≤m_max the exact least simultaneous cap is
```
K_min(m) = max(K₀,
  a−u−v + ceil((Lu+Rv−a + rs·max(0,m−a+û+ṽ))/(LR))).
```
Here û denotes the high row quota u+1_(r>0). Thus if either shore has no high-quota vertices, imposing any feasible floor is free. In general the cost is a rounded linear function of the high–high lower bound, clipped below at the cap-only optimum.

**Why there is just one cut.** By the balanced-margin argument in the earlier proof, it is enough to take u and u+1 row quotas and v and v+1 column quotas. The cut certificate reduces to corners with row index i∈{0,L,b}, column j∈{0,R,c}. Cuts with i=0 or j=0 are exactly the lower-bound row/column budgets, implied by feasibility of m alone. Cuts with i=b or j=c see no lower-bound rectangle, and follow from K≥K₀. Cell capacity nonnegativity also follows from K≥K₀ (and K≥m follows from the fixed mean of a(b−1)(c−1)/(bc) host pages). So only (L,R) can couple the two requests. At that corner the low–low upper rectangle has LR(K−a+u+v) places of capacity, and the opposite high–high rectangle has rs·max(0,m−a+û+ṽ) mandatory entries. The net cut demand is Lu+Rv−a. Solving exactly for K gives the displayed formula. If r or s vanishes the only corner is already a boundary cut and adds no constraint.

**Unbounded surcharge.** Take b=c=d≥3 and a=d(d−1)−1. There is one low-quota row and column, each with quota d−2, and all others have quota d−1. Write K₀=a−2(d−2). This is a necessary cap, since the balanced low–low spine has at least that many pages. It is attainable: leave low–low zero, put ones in d−2 cells of each low arm, and fill the high–high square with ones except for a matching of d−2 zeros pairing exactly the rows and columns already receiving a one on a low arm. The individual floor optimum is m_max=K₀−1. At that floor every high–high omission cell must be at least one; saturating each high quota forces that whole square to one and both low arms to zero. Hence all d−2 low quotas concentrate in one cell, and the simultaneous cap is exactly K₀+d−2=(d−1)². So the previous one-page counterexample is the first of an unbounded family. For d=10, the floor is 72, the cap alone 73, and the joint cap 81.

**Independent finite replay.** The following directly enumerated 124,801 nonnegative omission matrices with a≤6 and 2≤b,c≤4. It computed page counts with each matrix's own quotas, then matched all 99 floor-specific exact caps with the one-cut formula.

```javascript
function solve(a,b,c){
 const u=Math.floor(a/b),v=Math.floor(a/c),r=a%b,s=a%c,l=b-r,h=c-s;
 const U=i=>i*u+Math.max(0,i-l),V=j=>j*v+Math.max(0,j-h);
 let K0=a-u-v;
 for(const i of [l,b])for(const j of [h,c])K0=Math.max(K0,a-Math.floor((a+(j-1)*U(i)+(i-1)*V(j))/(i*j)));
 const uh=u+Number(r>0),vh=v+Number(s>0);
 const m=Math.min(a-uh-v+Math.floor((uh-s)/c),a-vh-u+Math.floor((vh-r)/b));
 const x=Math.max(0,m-a+uh+vh);
 let K=Math.max(K0,a-u-v+Math.ceil((l*u+h*v-a+r*s*x)/(l*h)));
 return {a,b,c,K0,K,m,x};
}
let checked=0,comps=0;
for(let b=2;b<=4;b++)for(let c=2;c<=4;c++)for(let a=1;a<=6;a++){
 let by=[],A=Array(b*c).fill(0);
 function rec(j,r){if(j+1===A.length){A[j]=r;comps++;
 const R=Array(b).fill(0),C=Array(c).fill(0);for(let i=0;i<b;i++)for(let k=0;k<c;k++){R[i]+=A[i*c+k];C[k]+=A[i*c+k];}
 let m=Infinity,K=0;for(let i=0;i<b;i++)for(let k=0;k<c;k++){let z=a-R[i]-C[k]+A[i*c+k];m=Math.min(m,z);K=Math.max(K,z);}
 for(let t=0;t<=m;t++)by[t]=Math.min(by[t]??Infinity,K);
 return;}for(let x=0;x<=r;x++){A[j]=x;rec(j+1,r-x);}}
 rec(0,a);const e=solve(a,b,c),u=Math.floor(a/b),v=Math.floor(a/c),r=a%b,s=a%c,l=b-r,h=c-s;
 if(by.length!==e.m+1)throw Error("floor");
 for(let m=0;m<=e.m;m++){const x=Math.max(0,m-a+u+v+Number(r>0)+Number(s>0));
 const K=Math.max(e.K0,a-u-v+Math.ceil((l*u+h*v-a+r*s*x)/(l*h)));
 if(by[m]!==K)throw Error([a,b,c,m,K,by[m]]);checked++;}
}
if(checked!==99||comps!==124801)throw Error("coverage");
```

An A–B edge still has c−1 pages and an A–C edge b−1 independently. This derivation compares the host-spine interval, without importing unsupported floor or cap claims for a graph outside the model.
