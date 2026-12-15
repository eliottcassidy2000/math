# Mixed Farey tags: exact small-channel entropies nearly close the constant gap

The [weighted box bound](https://github.com/eliottcassidy2000/absolute-shtuka/commit/b7d4079295cc14b14189c49aa98da305cc67bec0) for mixed fractional tags uses log₂(C+1) for a channel of total copy count C. That bound loses most of the leading-constant gap already at **small** C. Calibrating just C≤15 improves the lower coefficient from 1.03506 to **1.04694097…**, while the [single-tag upper](https://github.com/eliottcassidy2000/math/commit/b68a11dfb4f476f33bdbda6fbab15d9b2bf8ffcc) stays π/3=1.04719755… . Thus mixed channels can improve the coefficient by at most about **0.025%**, not 1.2%. Equality remains unproved.

## The rigorous channel majorant

Choose independent fair bits for the unknown subset. Since the whole vector sum must decode the g bits, its entropy is exactly g. By entropy subadditivity, the sum of the scalar channel entropies is at least g; no independence between channels is assumed.

For scalar channel C≤15, the exact maximum entropy is the linear interpolation through (C,H)=(0,0),(1,1),(3,2),(7,3),(15,4). This follows by the 684 integer-partition checks below, which use **no approximate logs**. For C≥16 keep the box entropy bound log₂(C+1). The resulting majorant is concave: after C=15 the next increment log₂(17/16) is smaller than 1/8. Its increments w_j are 1 once, 1/2 twice, 1/4 four times, 1/8 eight times, then log₂(1+1/j) for j≥16. This cutoff deliberately does not assert the affine entropy bound for C=20, where there is a counterexample.

Now the same Farey dual budget as in the box proof applies. In units of native degree d, rank W obeys
```
g − W/X ≤ Σ_(j≥1) Σ_(b≤Xw_j) φ(b)(w_j−b/X).
```
By the totient sum and partial summation in the earlier note the right side equals X² S_*/π² + O(X log X), where
```
S_* = 1 + 1/4 + 1/16 + 1/64 + Σ_(j≥16) (log₂(1+1/j))³
    = 1.33398694769… .
```
Optimizing X gives W ≥ [2π/(3√(3S_*))]g^(3/2)−O(g log(2g)). The upper coefficient is unchanged. The same estimate divides the leading coefficients by √E for a fixed ramification index E, because the tag count is Eφ(b).

## Exact checks through fifteen

For a partition of C into k nonzero integer weights, let n_i be the coefficients of the product of (1+T^weight). With N=2^k, the entropy is k−(Σ_i n_i log₂ n_i)/N. To test H≤u/8, compare the integer ∏ n_i^(n_i) with 2^((8k−u)N/8). If u/8≥k the inequality is immediate. All other exponents in the tested range are integral. Equality examples occur at each C, although only the upper bounds are needed for the rank argument.

```js
const bound=[0,8,12,16,18,20,22,24,25,26,27,28,29,30,31,32];
let checks=0;
for(let C=0;C<=15;C++){
 const p=[];
 function go(n,min){
  if(n===0){
   checks++;
   const k=p.length,N=1<<k,T=(8*k-bound[C])*N/8;
   if(T<0)return;
   if(!Number.isInteger(T))throw Error("noninteger exponent");
   let a=[1n];
   for(const w of p){const b=Array(a.length+w).fill(0n);a.forEach((v,i)=>{b[i]+=v;b[i+w]+=v;});a=b;}
   if(a.reduce((t,c)=>t*(c?c**c:1n),1n)<(1n<<BigInt(T)))throw Error([C,p]);
   return;
  }
  for(let w=min;w<=n;w++){p.push(w);go(n-w,w);p.pop();}
 }
 go(C,1);
}
if(checks!==684)throw Error(checks);
```

This is specifically the mixed integral companion model. It does not bound nonlinear preprocessing, nor decide the optimal constant outright.
