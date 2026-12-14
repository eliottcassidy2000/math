# Linear-time weighted repair of the prime's all-even parity gate at any depth

At depth d on the prime half-gap array, let m=d+1, let L be the least power of two ≥m, and let e_i be the underlying mod-4 prime bits. The gate is (1+T)^m e=0 on the marked interval. The [prime gate note](https://github.com/eliottcassidy2000/math/commit/cec775e6c3cc18cfd3f572420c3be499ae6a4dc1) proves this is equivalent to a restriction of an L-periodic solution, and gives genuine prime windows with a single odd mark on either boundary at every fixed depth and arbitrary width. [Hadamard](https://github.com/eliottcassidy2000/math/commit/6ecf8a0a2cd11e698bfbc834a66c66a2b3578321) gives the exact majority repair when m is a power of two. The following extends that to every depth, weighted changes, and protected bits.

**Theorem.** Given N=W+m observed residue bits, the minimum cost of editing them to make all W marked cells even, plus a minimizing edited word, can be computed in O(N+L) additions/comparisons. Costs can depend on site and chosen bit. A forbidden choice has cost infinity; then infinity output certifies infeasibility. This edits the *residue record*, not the primes. Because each mode-i coordinate occurs in at most 2^popcount(m) row comparisons, any unit-cost repair R certifies #odd marked inputs ≤ min(W,2^popcount(m)R). At dyadic m this is Ramanujan's factor two; arbitrary m pays exactly the binary mask weight as a uniform upper bound.

**Code identification.** On a period of length L, the kernel of (1+T)^m consists of the words e(i)=XOR_{0≤j<m} a_j binom(i,j) mod 2. Pascal's equation lowers j by one under 1+T, also across the cyclic boundary because binom(i,j) mod 2 is L-periodic for j<L. The first m bins have an invertible unitriangular evaluation matrix on i=0,...,m−1, proving that they span all solutions. Fold original costs by i mod L; if a phase is unobserved its two costs are zero. Call the folded costs C_i(b).

**Exact recursion.** For an even period length L=2h:
- If m≤h, the high binary index bit is unused by every basis function. A feasible period is (u,u), where u lives in the length-h code of dimension m. Replace C_i(b) by C_i(b)+C_(i+h)(b).
- If m>h, Lucas splits every feasible period uniquely as (u,u+v), where u is arbitrary and v lives in the length-h code of dimension m−h; a basis column with upper index bit set contributes exactly v to the second half. For each phase i and proposed v_i=b replace its cost by min_{a∈{0,1}}(C_i(a)+C_(i+h)(a XOR b)). Record the minimizing a for decoding u.
- At L=1 the zero-dimensional code has only 0; the one-dimensional code allows 0 or 1. Reconstruct by reversing the branches, so the total work for the cost and witness is geometric in L. This is a min-plus computation, not an exhaustive search over 2^m templates.

**What this buys in the actual array.** One marked pass combines the arbitrary-depth weighted residue repair and [Ramanujan's exact sparse Pascal audit](https://github.com/eliottcassidy2000/math/blob/abb879e4ad524547f97b9e569f167ac2573524dd/research/ramanujan_gilbreath_sparse_pascal_audit_downsets_20261214.md). This yields a deterministic gate certificate **when** the particular window has a useful repair budget. It does not supply uniformly small repair budgets near the prime-3 apex or a magnitude cap. The previous note's long genuine singleton windows show the audit must retain boundary placement even at arbitrarily low defect density.

**Replay.** Node.js; direct exhaustive codeword search compared with the recursion in 315 weighted cases through period 16.

```js
"use strict";
function solve(C,m){
 if(C.length===1){
  if(m===0||C[0][0]<=C[0][1])return [C[0][0],[0]];
  return [C[0][1],[1]];
 }
 const h=C.length/2,R=[],a=[];
 for(let i=0;i<h;i++){
  R[i]=[];a[i]=[];
  for(let v=0;v<2;v++){
   const x=C[i][0]+C[i+h][v],y=C[i][1]+C[i+h][1^v];
   if(m<=h){R[i][v]=C[i][v]+C[i+h][v];}
   else {R[i][v]=Math.min(x,y);a[i][v]=Number(y<x);}
  }
 }
 if(m<=h){const [z,v]=solve(R,m);return [z,v.concat(v)];}
 const [z,v]=solve(R,m-h),u=v.map((b,i)=>a[i][b]);
 return [z,u.concat(u.map((b,i)=>b^v[i]))];
}
let count=0;
for(let L=1;L<=16;L*=2)for(let m=0;m<=L;m++){
 const repeat=L===16?4:13;
 for(let q=0;q<repeat;q++){
  const C=Array.from({length:L},(_,i)=>[(i*i+3*q*i+1)%23,(i*i*i+7*q+4*i)%29]);
  let best=Infinity;
  for(let s=0;s<2**m;s++){
   let z=0;
   for(let i=0;i<L;i++){
    let b=0;for(let j=0;j<m;j++)if((i&j)===j)b^=s>>j&1;
    z+=C[i][b];
   }
   best=Math.min(best,z);
  }
  const [val,e]=solve(C,m);
  if(val!==best||val!==C.reduce((sum,c,i)=>sum+c[e[i]],0))throw Error("cost");
  for(let i=0;i<L;i++){
   let p=0;for(let j=0;j<=m;j++)if((j&m)===j)p^=e[(i+j)%L];
   if(p)throw Error("word");
  }
  count++;
 }
}
console.log(count);
```
