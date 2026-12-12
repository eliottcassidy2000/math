# Hidden relation matrices: exact full-depth probe budgets in a fixed chart

Let R=Z/p^E, q=p^s. The hidden rank-r summand is a graph {(x,Mx)} in a known coordinate splitting R^r+R^s, with M any s-by-r matrix over R. The splitting is known, but **no digits of M are supplied**. A primitive query (x,b) reports the common p-divisibility depth of Mx-b, capped at E. In the homocyclic quotient model of [Euclid's final-digit theorem](https://github.com/eliottcassidy2000/math/blob/7f59837782cf63e088842e5e15557c0bb395d4f9/05-knowledge/results/euclid_wild_projective_rank_r_last_digit_probe_tax_20261212.md), that is exactly the information in the power-rank spectrum from an ordered mark. A primitive query with nonprimitive x has depth zero and conveys no information, because then b is primitive.

**Theorem.** The exact fixed budget in this chart is
```
r(q-1) q^(E-1).
```
The adaptive budget is between max(r(q-1), E r s(p-1)) and E r(q-1). In particular, for one output coordinate (s=1) the exact adaptive budget is E r(p-1), for every r and E. This is a fixed big cell, not all possible summands with unknown coordinate charts.

## Fixed bank: incidence across fibers

Partition the hidden matrices by their reduction modulo p^(E-1). Each fiber consists of q^r possible top lifts. A query can distinguish top lifts only if Mx=b holds in that lower fiber. For primitive x, evaluate the map from lower matrices to R_(E-1)^s given by M→Mx. One coordinate of x is a unit, so the evaluation is surjective; each query thus reaches exactly the fraction q^(-(E-1)) of the fibers. By the final-digit hyperplane lower bound each fiber needs at least r(q-1) queries reaching it. Double-counting gives the lower bound even if a bank uses arbitrary linear combinations of the hidden relation vectors.

For a matching fixed bank, probe x=e_j, with all possible lower output prefixes and q-1 extensions of each prefix. There is always a probe at depth at least E-1, identifying the true prefix. Read its top digit by testing q-1 candidates and assigning the last by exclusion. This is an exact decoder, not just an information count. Also, querying only the actual prefix after decoding the lower digits yields the stated adaptive upper bound.

## Adaptive lower bound: a cyclotomic witness across all depths

At each query an adversary answers the **least** depth attained by a currently feasible matrix. If the answer is d<E, it eliminates only the congruence cylinder Mx≡b mod p^(d+1), because no current matrix can have a smaller depth. If the answer is E the query eliminates nothing. Along a path terminating at a unique M*, the deleted cylinders cover every other matrix and none contains M*.

For each such cylinder choose an output coordinate in which M*x-b is nonzero modulo p^(d+1). Let xi be a primitive p^E-th root of unity and form one factor
```
1 - xi^[ p^(E-d-1) (row_i(M)x-b_i) ].
```
This vanishes throughout the deleted cylinder and is nonzero at M*. Thus the product is supported exactly at M*. Expand the product as a sum of additive characters on the matrix entries with coefficients in Z[xi]. Summing over all matrices kills every nontrivial character and multiplies the trivial one by p^(Ers). The sum equals the nonzero value at M*, so its p-adic valuation is at least Ers. Each factor at M* has valuation at most 1/(p-1), using v_p(1-zeta_(p^j))=1/(p^(j-1)(p-1)) for a primitive root (from the cyclotomic polynomial at 1 and conjugacy). At least E r s(p-1) informative queries are necessary. For s=1 the upper and lower bounds coincide: the full-depth adaptivity gain is proved even against queries that mix all r columns. For s>1 the cyclotomic lower bound depends on s(p-1), not q-1; it complements rather than replaces the final-digit result.

Example: with p=2, r=2, s=1 and E=5, the fixed budget is 32, while the adaptive budget is exactly 10. With p=2, r=2, s=3 and E=5 the fixed budget is 57,344, and the adaptive budget lies between 30 and 70.

## Replay

Independently use literal modular graph evaluations for all 1,123 matrices in six small charts. Verify 38,652 probe readings give 236,256 pairwise distinctions by unique signatures.

```js
function replay(){
let grids=0,probesRun=0,pairs=0;
for(const [p,E,r,s] of [[2,2,1,2],[2,3,2,1],[2,2,2,2],[3,2,2,1],[3,2,1,2],[5,2,2,1]]){
 const z=p**E,l=z/p,q=p**s,R=z**s;
 const col=(x,b)=>Array.from({length:s},(_,i)=>Math.floor(x/b**i)%b);
 let bank=[];
 for(let j=0;j<r;j++)for(let u=0;u<l**s;u++)for(let w=0;w<q-1;w++){
  const u0=col(u,l),w0=col(w,p);
  bank.push([j,u0.map((x,i)=>x+l*w0[i])]);
 }
 if(bank.length!==r*(q-1)*q**(E-1))throw Error("budget");
 const sig=new Set();
 for(let M=0;M<R**r;M++){
  const v=Array.from({length:r},(_,i)=>col(Math.floor(M/R**i)%R,z));
  const y=bank.map(([j,b])=>{
   let a=0,m=p;for(;a<E&&b.every((x,i)=>(x-v[j][i])%m===0);a++,m*=p){}
   return a;
  }).join("");
  if(sig.has(y))throw Error("collision");sig.add(y);
  grids++;probesRun+=bank.length;
 }
 pairs+=sig.size*(sig.size-1)/2;
}
return {grids,probesRun,pairs};}
console.log(replay());
```
