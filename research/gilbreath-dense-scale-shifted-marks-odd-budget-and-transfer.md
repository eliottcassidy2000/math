# At dense binary scales an odd number of shifted marks never saves a read

Following the [shifted Rule-90 mark budget](https://github.com/eliottcassidy2000/each-problem/blob/f26aa8ca877fdfd5de51b89f7180dee91f683f3e/gilbreath/optimal-placement-of-shifted-rule90-marks.md), take s=M−1 with M=2^m≥4, in the two-value row model. Both endpoints are already known. A pooled mark is any depth-s XOR window; a direct read gives one named coordinate. Over F₂, choose a polynomial Q of degree ≤2s indicating which pooled windows to XOR. The remaining direct reads are precisely the support away from the endpoints of
```
(1+X)^(3s) + W(X) Q(X),     W=1+X+···+X^(M−1).
```
The absolute minimum for a prescribed set of pooled observations is the minimum over its subsets; optimizing over at most r chosen observations is therefore equivalent to optimizing over wt(Q)≤r. This is an exact linear criterion for recovery, not an overlap heuristic.

## Odd subsets cannot help

Write p_i for the prefix parity of Q, with p_i=0 for i<0 and terminal parity b for i≥2M−2. In a column t modulo M, t=0,...,M−1, put a_t=p_t and h_t=p_(M+t). The three coefficients of WQ at indices t, M+t, 2M+t are
```
(a_t, a_t XOR h_t, h_t XOR b).
```
The corresponding apex coefficients are (u_t,0,u_t), where u_t=1 for t≡0,1 mod 4 and is zero otherwise. This follows from 3s=2M+(M−3); all supported addresses are in the two lobes whose lower bits are submasks of M−3. The three residual coefficients in every column have parity b. If b=1, then each full, unmarked column t=1,...,M−4 needs at least one direct read. Additionally the last two columns t=M−2,M−1 have third coefficient zero, because h_t=b and u_t=0. Their first two coefficients have odd total and require one read in each. Thus any odd-weight Q requires **at least M−2 direct reads**, the entire no-pooling budget. The columns containing marked endpoints were not used in this lower bound.

## A four-state exact mixed-budget algorithm

The column state (a_t,h_t) is binary of width two. Fix A=a_(M−1) and b in advance (four cases). The incoming state at t=0 is (0,A), since the second row starts immediately after the first. At t=M−2 require h_t=b, and end at (A,b). The total number of pooled marks is the sum of Hamming distances between consecutive column states: these are exactly the changes in prefix parity along the two original rows (the last column's second-row change is forced to be zero). The direct cost is the Hamming weight of the three residual bits, omitting t=0 in the first row and t=M−3 in the third, and ignoring out-of-strip entries of the third row. Keeping a counter for up to r pooled marks yields an exact O(Mr)-step dynamic program. This also explains why selecting marks by raw overlap can be misleading.

For example, at s=15 the optimal direct read bills for at most 0–3, 4–7, 8–11, 12–15, and 16 pooled marks are respectively **14, 10, 6, 3, 0**. At s=31 the corresponding bills in successive four-budget blocks are 30,26,22,18,14,10,6,3,0. These rows are exact dynamic-program outputs, not an asserted closed formula for the whole dense-scale family.

```javascript
function curve(M,R=2*M-1){
 const best=Array(R+1).fill(1e9);
 for(let A=0;A<=1;A++)for(let b=0;b<=1;b++){
  let D=Array.from({length:4},()=>new Int32Array(R+1).fill(999999));D[A][0]=0;
  for(let t=0;t<M;t++){
   const E=Array.from({length:4},()=>new Int32Array(R+1).fill(999999)),u=+(t%4<2);
   for(let i=0;i<4;i++)for(let j=0;j<4;j++){
    if(t===M-1&&((j>>1)!==A||(j&1)!==b))continue;
    if(t===M-2&&(j&1)!==b)continue;
    const c=((i>>1)^(j>>1))+((i&1)^(j&1));
    const h=(t===0?0:(u^(j>>1)))+((j>>1)^(j&1))+(t>=M-3?0:(u^b^(j&1)));
    for(let r=0;r+c<=R;r++)E[j][r+c]=Math.min(E[j][r+c],D[i][r]+h);
   }
   D=E;
  }
  for(let k=0;k<=R;k++)best[k]=Math.min(best[k],D[A*2+b][k]);
 }
 for(let r=1;r<=R;r++)best[r]=Math.min(best[r],best[r-1]);
 return best;
}
const a=curve(16);
if([0,4,8,12,16].map(i=>a[i]).join()!=="14,10,6,3,0")throw Error("budget");
```

This is a binary observer result. The [three-mark single pulse count](https://github.com/eliottcassidy2000/math/blob/6546da92a0c8cd97f6e02f0fa3066f141f596331/research/gilbreath-three-mark-single-pulse-sharp-query-budget.md) gives the initial M−2 for these scales; the [Sudoku named seam](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md) illustrates a different situation where pooling discards information. Neither extends integer height guarantees to actual prime rows.
