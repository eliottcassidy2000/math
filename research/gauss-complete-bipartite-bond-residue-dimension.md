# Complete bipartite graphs have exact binary bond dimension

Let d_p(G) be the least d for which vertex charges in the additive vector space F_p^d sum to zero and have nonzero sum on every shore of a bond (a proper nonempty set whose induced graph and induced complement are connected). Using the additive group of F_(p^d) is equivalent. This is the finite residue test in the [graphic charge construction](https://github.com/eliottcassidy2000/math/commit/0f63b46aed4345e64d1c2a299ac0f7b51210e1a9).

## Exact result in characteristic two

For a,b ≥ 1, **d_2(K_(a,b)) = min(a,b)**. In particular doubling both shores doubles the necessary residue degree and squares the necessary residue cardinality. K_(3,3) needs 8 elements, fewer than the 32 for Petersen in the same binary model.

**Upper bound.** Let a ≤ b. Put charge e at each B vertex. In a quotient by the line F_2 e, charge the first a−1 vertices of A by independent vectors and the last by their sum. Lift the last charge with the e component that balances the whole graph. A bond dividing A is detected already in the quotient. A bond not dividing A has a singleton B shore (the B shore is independent), detected by e. This works also for a=1.

**Lower bound.** Suppose d<a≤b. The case a=1 is immediate, so let a≥2. Let W be the span of B charges. A singleton A vertex is a bond. Every proper subset of B can be put on its side while keeping both shores connected. In characteristic two every element of W is a sum of a proper subset of B: if a full-index expression arises, remove any nonempty zero-sum index set, which exists as b>d. Thus every A charge lies outside W, so dim W≤d−1. Now every element of W can in fact be expressed by a nonempty proper subset. The only extra case is 0: since b−dim W≥2, there is a nonzero dependency other than the all-ones vector. For any nonempty proper A subset U, if its sum were in W, use such a nonempty proper B subset to cancel it. Both resulting shores contain vertices of both parts and so are connected. Consequently the projected A charges form a minimal zero-sum sequence in the binary quotient. Any a−1 of them are independent and W has dimension at least one because a singleton B vertex is also a bond. Hence d≥a, a contradiction.

A useful direct distinction is that every single B charge can be placed in **one** line for the optimum, whereas the quotient has to retain **a−1** independent A directions. Counting bonds alone does not expose that distinction.

## Odd-characteristic plateau at sufficiently unbalanced shores

For any prime p, write D=1+ceil((a−1)/(p−1)) with a≥2, a≤b. Then d_p≤D always and d_p=D whenever
`b > max(p, (p−1)(p^(D−1)−1))`.

To construct the upper bound, use a−1 basis-vector charges in the quotient, with no basis vector used more than p−1 times; append their negative sum. No nonempty subset of the first a−1 sums to zero, so the full list is again minimal zero-sum. Lift and balance as above. For the lower bound assume d<D. Every singleton B charge is nonzero. By pigeonhole there are p equal B charges e, and there is at least one further B vertex. Any point of the line F_p e can be represented by a nonempty proper subset of those B vertices (use p copies for zero). If any proper nonempty A sum projects to zero mod this line, choose B vertices with the opposite sum, creating a zero bond. Hence the a−1 first A charges in the quotient are zero-sum-free. A zero-sum-free sequence in F_p^r has length at most (p−1)r: the product of (1−[x]) over its terms in the group algebra has identity coefficient 1; on choosing a basis the augmentation ideal is (t_1,…,t_r) with t_i^p=0, so the product vanishes at any greater length. This forces d≥D. The displayed threshold on b is sufficient, not asserted sharp. In the binary case the separate argument above removes the large-shore requirement.

Scope: residue charges on graph bonds, not an integral unit bank or global Frobenius descent.

## Binary replay on 13 small complete bipartite graphs

This enumerates every candidate on small excluded dimensions, using root-free bond shores; the final vertex carries the balancing charge.

```js
for(let a=1;a<=4;a++)for(let b=a;b<=5;b++){
  const n=a+b, L=(1<<a)-1, R=((1<<n)-1)^L;
  const byLast=Array.from({length:n-1},()=>[]);
  const connected=x=>(x&(x-1))===0||!!((x&L)&&(x&R));
  for(let S=1;S<(1<<(n-1));S++)if(connected(S)&&connected((L|R)^S)){
    const v=[];for(let i=0;i<n-1;i++)if((S>>i)&1)v.push(i);
    byLast[v.at(-1)].push(v);
  }
  function test(d){
    const c=[];
    function dfs(i){
      if(i===n-1)return true;
      for(let x=0;x<(1<<d);x++){
        c[i]=x;
        if(byLast[i].every(v=>v.reduce((s,j)=>s^c[j],0)!==0)&&dfs(i+1))return true;
      }
      return false;
    }
    return dfs(0);
  }
  if(!test(a)||test(a-1))throw Error([a,b]);
}
```
