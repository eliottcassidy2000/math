# The first unequal-index-sum escape has a discrete gap

**PROVED.** Extend [Cauchy's five-slot balance obstruction](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md). Let T(n)=(n³−n)/6, and constrain five positive indices to m+r_i with integer |r_i|≤v, where 3≤v≤m/4. Put R=∑T(m+r_i)−5T(m). Among all offset vectors with strictly negative index-sum displacement ∑r_i, the two greatest distinct residuals are

    E = m(4v²−m+1)/2,
    E−Δ, where Δ=(v−2)(2m−v−1)/2.

The first is attained only by permutations of (v,v,−1,−v,−v), and the runner-up by (v,v,−2,−v+1,−v). Neither depends on a cubic-surface point-count bound.

Consequently for targeted residual R=md≥0 with md<(3m²−1)/6, a witness with nonzero index-sum displacement requires

    v ≥ (1/2) √(m−1+2d).

Moreover among all residuals in (E−Δ,E] the only possible nonzero-displacement witness is the top configuration. If m is even, E is not a multiple of m, so **every** multiple of m in this interval still forces ∑r_i=0. When that interval meets the short Clebsch shell this gives a discrete extension past the continuous radius threshold. It does not exclude unrestricted or uneven Pollock representations.

## Proof

For ∑r_i=−1, take any two interior offsets x≤u and move them to x−1,u+1. The sum is preserved and the residual strictly increases, since T(n)−T(n−1)=n(n−1)/2 increases at positive indices. Iterate until at most one offset is interior. Four endpoints have sum an even multiple of v; to hit sum −1 the only possible endpoint sum is 0, and all five cannot be endpoints. Hence the final configuration is (v,v,−1,−v,−v), whose residual is E by pairing the opposite offsets.

The runner-up must be one discrete spreading move away from the top. Reversing a move means balancing two of the three distinct top-value pairs (u,x)=(v,−1),(−1,−v),(v,−v) to (u−1,x+1). The loss is

    T(m+u)−T(m+u−1)−T(m+x+1)+T(m+x)
       = (u−x−1)(2m+u+x)/2.

For v≥3 the smallest of the three losses is Δ, from (−1,−v). All three candidate predecessors lie in the cube, so the value is attained. If ∑r_i≤−2, increase one or more coordinates until their sum is −1; this raises R by at least (m−v)(m−v+1)/2. This exceeds Δ, because v≤m/4 gives a lower bound 9m²/32 while Δ<vm≤m²/4. Thus more negative sums cannot reach the runner-up. If ∑r_i≥1, the exact expansion has linear term at least (3m²−1)/6 and the remainder ∑r_i²(3m+r_i)/6 is nonnegative. For the stated target only the zero or negative slice survives. The necessary radius follows from md≤E.

**Dictionary.** Moving an integer unit of index between two marked slots is a local edit that preserves the sum. The terminal extreme remains identifiable after forgetting labels, but the sorted profile and the source pair are needed to compute the edit cost. The graph of coordinate transfers is not the Clebsch surface's Petersen line-incidence graph. The calculation sharpens the entrance to the Clebsch slice; its arithmetic point-count and golden contacts are separate.

## Exact replay (Node.js)

```js
const T=n=>(n*n*n-n)/6;
let pairs=0,certs=0;
for(let v=3;v<=12;v++)for(const m of [4*v,4*v*v-1,4*v*v,4*v*v+1]){
 const base=5*T(m), E=m*(4*v*v-m+1)/2;
 const delta=(v-2)*(2*m-v-1)/2, levels=new Set(), witnesses=[];
 for(let a=-v;a<=v;a++)for(let b=a;b<=v;b++)for(let c=b;c<=v;c++)for(let d=c;d<=v;d++){
  for(let e=d;e<=Math.min(v,-1-a-b-c-d);e++){
  const z=[a,b,c,d,e].reduce((s,x)=>s+T(m+x),0)-base;
  levels.add(z);
  if(z>E-delta)witnesses.push([a,b,c,d,e]);
  certs++;
  }
 }
 const values=[...levels].sort((a,b)=>b-a);
 if(values[0]!==E||values[1]!==E-delta||JSON.stringify(witnesses)!==JSON.stringify([[-v,-v,-1,v,v]]))throw Error(JSON.stringify({m,v,values:values.slice(0,3),witnesses}));
 pairs++;
}
console.log({pairs,certs});
```

641,332 ordered-by-size negative-sum vectors at 40 radius/center settings reproduce both levels and the unique top orbit.
