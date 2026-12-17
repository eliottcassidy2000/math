# Zero runs give a stronger all-depth Gilbreath matching veto at the same linear cost

The [parity-residual matching](https://github.com/eliottcassidy2000/math/blob/74e68584c85886e42bba68766c0a43aed95e3024/research/ramanujan-gilbreath-parity-residual-matching-veto.md) counts odd orbit values once, then matches the unpaid even heights. A **zero old driver forces equality**, not just a vacuous inequality. Group consecutive equal new values across zero old drivers before running the matching. This is the same distinction between a [real address block and the seam at its end](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/restricted-gcd-block-steering-and-trapezoid-cost.md).

**Result.** The grouping gives an exact relaxation of zero-fold equalities, fixed parity, and adjacent-sum constraints, at **O(L) arithmetic operations across all starting depths**. It dominates ordinary parity-residual matching and can improve the two-append veto strictly. On the synthetic rooted half-gap word (1,1,2,2,2,4,6), the old edge is (6,2,0,2,0,1,1). The first gate needs a suffix budget 5; the ordinary bound is 3 and the grouped bound is exactly 5. The grouped test certifies every hypothetical first half-gap from 0 to 13 and every second half-gap within the resulting ceiling. All 13 positive first gaps are covered, but no actual prime occurrence of this edge is asserted.

## Capacitated path and linear-time scan

For a fixed starting parity, each grouped vertex j has a common orbit value p_j+2u_j and multiplicity m_j (the number of equal occurrences). The objective is the known parity cost Σm_j p_j plus twice the minimum of Σm_j u_j. Across nonzero old driver d_j, adjacent sums require u_j+u_(j+1)≥w_j=max(0,(d_j−p_j−p_(j+1))/2). The weights are integers by parity propagation. The primal is a weighted path covering LP. The dual is a path matching with integer capacities: maximize Σw_j y_j with y_(j−1)+y_j≤m_j and y≥0. The path incidence matrix is totally unimodular (sign alternating rows to obtain an oriented incidence matrix), so both integer optima agree. Compared to the original relaxation, the grouped primal has all its constraints and adds the zero equalities, so its lower bound cannot decrease.

For each suffix group j, let D_j(k) be its optimal dual value when k units of capacity remain at the first group. For k=0,…,m_j,
```
D_j(k) = max over 0 <= z <= min(k,m_(j+1))
         [w_j*z + D_(j+1)(m_(j+1)−z)].
```
At the last group D=0. Inductively its discrete increments are nonnegative and nonincreasing: increments of the expression being maximized are w_j minus the increments of the next table in reverse order, then clipped below by zero, with zeros beyond the next capacity. One pass over m_j cells computes the table. Starting inside a zero run merely reduces its multiplicity, so every suffix beginning there is already answered by its table. Sum of capacities is L+1. Run twice for the two initial parities and take the minimum separately at every depth.

A hole-free old edge with driver a_i passes the sufficient two-append test if a_i is at most one plus the grouped budget for new values starting at i+2 (use 0 past the tip). This uses z_i−z_(i+1)≤a_i, as in the source veto. For the single positive edge of weight 2b between two r-fold zero groups, the plain matched value is 2b but the grouped and true orbit minima are both 2br. Thus the compression can close an arbitrarily large relaxation gap without paying the height-dependent cost of a full fold-orbit search.

## Replay
```js

function lower(a, collapse=true){
 const L=a.length, B=[];
 let start=0; for(let i=0;i<=L;i++)if(i===L||a[i]!==0||!collapse){B.push([start,i-start+1,a[i]??0]);start=i+1}
 const ans=new Array(L+1).fill(Infinity);
 for(let p0=0;p0<2;p0++){
  let p=p0,bits=[],sum=0;
  for(const[,m,d]of B){bits.push(p);p^=d&1;}
  let next=[0], cap=0;
  for(let j=B.length-1;j>=0;j--){
   const [s,m,d]=B[j], p=bits[j],r=bits[j+1]??0,c=Math.max(0,(d-p-r)/2);
   const psi=[0];
   for(let k=1;k<=m;k++)psi[k]=psi[k-1]+(k<=cap?Math.max(0,c-(next[cap-k+1]-next[cap-k])):0);
   for(let k=1;k<=m;k++)ans[s+m-k]=Math.min(ans[s+m-k],sum+p*k+2*(next[cap]+psi[k]));
   sum+=p*m;for(let k=0;k<=m;k++)psi[k]+=next[cap];next=psi;cap=m;
  }
 }
 return ans;
}
function hf(a){let r=1;for(let j=a.length-1;j>=0;j--){if(a[j]>r)return false;r+=a[j]}return true}
const ok=(a,L)=>a.every((x,i)=>x<=1+(L[i+2]??0));
const step=(a,x)=>a.reduce((b,y)=>(b.push(Math.abs(b.at(-1)-y)),b),[x]);
const exact=(a,j)=>{let m=1+a.slice(j).reduce((s,x)=>s+x,0),best=Infinity;
 for(let k=0;k<=m;k++)best=Math.min(best,step(a.slice(j),k).reduce((s,x)=>s+x,0));
 return best;
};


let a=[];
for(const x of [1,1,2,2,2,4,6]){
 a=step(a,x);if(a.at(-1)>1)throw Error("boundary");
}
if(a.join()!=="6,2,0,2,0,1,1"||!hf(a)||
   lower(a,false)[2]!==3||lower(a,true)[2]!==5||
   ok(a,lower(a,false))||!ok(a,lower(a,true)))throw Error("witness");
for(let x=0;x<=13;x++)if(!hf(step(a,x)))throw Error("renewal");
for(let n=0;n<=6;n++)for(let h=0;h<5**n;h++){
 const b=Array.from({length:n},(_,i)=>Math.floor(h/5**i)%5),u=lower(b,false),v=lower(b);
 if(v.some((y,i)=>y<u[i]||y>exact(b,i)))throw Error("invalid");
}

```

This supplies a stronger inexpensive veto, not uniform renewal on actual primes.
