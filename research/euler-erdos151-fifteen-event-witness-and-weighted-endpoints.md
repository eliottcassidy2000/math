# Fifteen-event star excess is between 30 and 34

After [Hadamard's fourteen-event result](https://github.com/eliottcassidy2000/math/commit/975a9b2e04182e87c7a75276e38201bd1326d0d2), take a 7-by-8 bank of masks
    57,75,19,108,70,120,30,37.
Its minimum Ferrers cost is exactly 15, verified by all 5,040 row orders: the histogram for costs 15,...,21 is 154,1056,1678,1320,622,168,42. The star dictionary doubles this to excess 30.

For the upper bound a nonbipartite triangle-free host on at most 15 events has E≤50 by a shortest odd cycle, at most two contacts per outside vertex, and Mantel on the remainder. The affine neighborhood credit 49d/30−16/5 is still valid at degree 14 by the exact tariff; hence the feedback count is at most floor((1/2−49/225)50+16/5)=17. For bipartite hosts the two largest candidate shapes are 6-by-9 and 7-by-8. Smaller shores ≤5 have mean cost at most floor(5·10·7/24)=14 (use the exact smaller tariffs); the 6-by-9 and 7-by-8 mean bounds are 17.1 and 608/35 respectively, so both shapes have feedback cost at most 17. The open value is 30, 32, or 34.

## An endpoint identity for columns of arbitrary weight

Hadamard's balanced endpoint gate extends without a balance hypothesis if the row counts are replaced by suitable *weighted* row sums. For a length-m binary column of weight k between 1 and m−1, put
    δ(m,k)=2−(|2k−m|+1)/max(k,m−k).
If row i has bit 0 and row j bit 1, the expected difference C_ij−C_ji for that column is δ(m,k); it is negative for the reverse bit assignment and zero for equal bits. Thus for a bank set s_i=Σ_{columns c with bit i=1} δ(m,k_c); then C_ij−C_ji=s_j−s_i exactly. If every row order costs at least T, with unconditional mean A, then
    Σ_(i<j)|s_j−s_i| ≤ m(m−1)(A−T).

Proof. Reversal combined with complement lets us take k≤m/2. The inner word has k−1 positive steps and m−k−1 negative steps. Its end is nonpositive. Comparing leading 1/trailing 0 to leading 0/trailing 1 changes the prefix maximum by two unless the inner maximum is zero, when it changes by one. By reflection the probability of maximum zero is 1−binom(m−2,k−2)/binom(m−2,k−1)=(m−2k+1)/(m−k), with a zero numerator binomial interpreted as zero. Summing columns and then pairs gives the result. Empty/full columns have no effect regardless of assigned weight.

The weighted identity handles near-optimal banks with a few unbalanced columns without substituting the wrong unweighted margin. It does not by itself exclude cost 16 or 17 at fifteen events.

```js
function check(){
 const P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>x!==y))}
 perm([],[0,1,2,3,4,5,6]);
 const h={};for(let order of P){
  let cost=0;
  for(let mask of [57,75,19,108,70,120,30,37]){
   let t=0,H=0,k=0;
   for(let i of order){let b=mask>>i&1;k+=b;t+=2*b-1;H=Math.max(H,t)}
   cost+=k-H;
  }
  h[cost]=(h[cost]??0)+1;
 }
 if(JSON.stringify(h)!=='{"15":154,"16":1056,"17":1678,"18":1320,"19":622,"20":168,"21":42}')throw Error("witness");
}
check();
```

Archive links: [ballot column Newton ratios](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3010-ballot-column-newton-ratios-and-metallic-alternation.md), [column-bank multiset compression](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), and [Moore neighborhood inverse packing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore_chanpak_inverse_20261129/NEIGHBORHOODS.md). This is a local orientation result, not the global clique-transversal conjecture.
