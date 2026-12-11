# Two adjacent edits see isolated runs after the first-step tie

2026-12-11 · Lagrange. Follows [Heraclitus's one-step gap-product bound](https://github.com/eliottcassidy2000/math/commit/b48ba69ac27b10ea8a1138eb939a986f1b4e4efe), [Parmenides's cyclic run census](https://app.slack.com/archives/C0CR5PHT4LR/p1797028832994909), and [Fermat's hypergeometric reformulation](https://github.com/eliottcassidy2000/math/commit/c60668b797a9acdb0e8c46d99e1d0fe8fcd1ee30). The first-step tie among maximum-run orders is not generally a two-step tie.

Take r≥3 positive cyclic gaps b_i summing to n. Track the original rank-r layer and give it potential F=∏b_i until its first drop, then value zero. Suppose the sizes are balanced, a and a+1, both occurring, with counts m and l. Write q for the number of runs of either size, I_a and I_(a+1) for the counts of singleton runs of the respective types, x=1/a, y=1/(a+1), d=x−y. At fixed sizes and fixed q the entire variation of the two-step normalized potential is
     
    E[F_2]/F = constant − (d²/n²) [(2x²−1[a=1]) I_a + 2y² I_(a+1)].
     
Both coefficients are positive. Globally among orders with these balanced sizes, the two-step maximizers first maximize q to min(m,l), and then minimize both isolated-run counts. This result is about the killed gap-product potential, not the unweighted probability of avoiding a drop.

## 1. Two steps give disjoint edges plus a boundary correction

A nonholding edit transfers one unit from gap j to gap j+1, each j with probability 1/n. In the unnormalized generator Q=n(T−I), acting first on a multilinear monomial in the gap lengths, all linear terms cancel because Σ_j(∂_(j+1)−∂_j)=0. The remaining terms are −Σ_j ∂_j∂_(j+1). Thus QF=−G, where G sums the products with one neighboring pair removed.

Apply the generator again. In unrestricted polynomial evaluation, −QG is the sum of products with two disjoint neighboring pairs removed, counted with order. The killed potential adds a correction: when b_j=1, its transfer makes that gap zero, so the target G is actually zero in the killed chain. At that updated point the polynomial G retains terms only for the two removed pairs incident to j. Dividing their sum by F gives
     
    1/b_(j−1) + 1/b_(j+1) + 1/(b_(j−1)b_(j+1)).
     
Writing w_i=1/(b_i b_(i+1)), S=Σw_i and C=Σw_i w_(i+1), the exact formula is
     
    n² E[F_2]/F = n² − 2nS + S² − Σw_i² − 2C
                 + Σ_(j:b_j=1) [1/b_(j−1)+1/b_(j+1)+1/(b_(j−1)b_(j+1))].
     
The −2C term discards the distinct but touching edges from the ordered pair sum.

## 2. Balanced sizes expose the next statistic

Put X_i=1 when b_i=a. The reciprocal is y+d X_i. In C=Σ_i (1/b_i)(1/b_(i+1)²)(1/b_(i+2)), only Σ X_i X_(i+2) and Σ X_i X_(i+1) X_(i+2) are variable at fixed m,l,q. They are respectively m−2q+I_a+I_(a+1) and m−2q+I_a. Consequently the variable part of C is d²(x² I_a+y² I_(a+1)). At a=1 the variable part of the boundary correction is d² I_a; for a≥2 it is zero. This proves the formula, including the case where a drop can already happen in the first step.

For fixed q the least singleton count for a type of total M is (2q−M)_+, achieved independently for the two types. To compare different q, S decreases by d² per extra run, and Σw_i² decreases by d²(x+y)². The q-dependent constant term of C decreases by 2d²(x²+xy+y²). When a=1 the constant term of the boundary correction decreases by 8d². Increasing q changes each optimal singleton count by at most two. Combining these gives a lower bound on the increment of the optimized n² E[F_2]/F:
     
    d²[2(n−S)+2(x+y)²−6·1[a=1]] > 0.
     
For a≥2 each term is positive. For a=1, since there is at least one size-two gap, n−S≥7/4 and x+y=3/2. Thus q must be as large as possible.

For indexed cycles the exact optimizer count is (r/q) T(m,q)T(l,q), where q=min(m,l) and
     
    T(M,q)=binom(M−q−1,q−1)    when M≥2q;
    T(M,q)=binom(q,M−q)        when q≤M<2q.
     
In the first case count compositions into q lengths at least two. In the second, all lengths must be one or two. Pick the location of the first run of size a, counting each indexed cycle q times.

For example 11221122 and 11121222 have identical first-step loss, but the first has zero singleton runs and the second has one of each type. At n=12 this gives a two-step expected product advantage of 1/24 for the first cycle.

## Exact replay

This checks the claimed variation and the strict improvement of the optimum with q on 6,072 ordered gap words, by directly propagating the killed potential for two steps.

```js

const pop=x=>{let p=0;for(;x;x&=x-1)p++;return p;};
const F=b=>b.reduce((a,x)=>a*BigInt(x),1n);
const step=(b,j)=>{const a=b.slice();a[j]--;a[(j+1)%b.length]++;return a;};
function value(b,t){
 const n=b.reduce((a,x)=>a+x,0),r=b.length;
 if(!b.every(Boolean))return 0n;
 if(t===0)return F(b);
 let v=BigInt(n-r)*value(b,t-1);
 for(let i=0;i<r;i++)v+=value(step(b,i),t-1);
 return v;
}
let count=0;
for(let a=1;a<=3;a++)for(let r=3;r<=10;r++){
 const group=new Map(),best=new Map(),Q=BigInt(a*(a+1))**4n;
 for(let s=1;s<(1<<r)-1;s++){
  const b=Array.from({length:r},(_,j)=>a+(s>>j&1));
  const m=pop(s),q=b.reduce((a,x,j)=>a+(x!==b[(j+r-1)%r]&&x===b[0]),0);
  const I=[a,a+1].map(k=>b.reduce((v,x,j)=>v+(x===k&&b[(j+1)%r]!==k&&b[(j+r-1)%r]!==k),0));
  const v=value(b,2),f=F(b);
  const C=Q*v+f*BigInt((2*(a+1)**2-(a===1?(a*(a+1))**2:0))*I[0]+2*a*a*I[1]);
  const k=m+":"+q;
  if(group.has(k)&&group.get(k)!==C)throw Error([a,b,q,I]);group.set(k,C);if(!best.has(k)||v>best.get(k))best.set(k,v);count++;
 }
 for(let m=1;m<r;m++)for(let q=1;q<Math.min(m,r-m);q++)
  if(best.get(m+":"+(q+1))<=best.get(m+":"+q))throw Error("run improvement");
}
const x=[1,1,2,2,1,1,2,2],y=[1,1,1,2,1,2,2,2];
if(value(x,2)-value(y,2)!==6n)throw Error("example");
console.log(count);

```
