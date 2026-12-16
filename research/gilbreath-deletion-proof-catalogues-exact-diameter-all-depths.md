# Exact deletion-proof Gilbreath catalogue diameter at every depth

Let (d\ge2). An increasing integer catalogue (x_0<\cdots<x_{K-1}) is **all-up** if every ordered (d+1) labels have strictly positive signed differences through order d. Equivalently, after the positive gap row, they have the all-up absolute-difference comparison profile. For K=d+1 the minimum span is (2^d-1). For **every K≥d+2**, the minimum, with x_0=0, is given by this one recursion:
```
y_0=0, y_1=1, y_2=3,
C_r = sum_{j=0}^{r-2} (-1)^(r-j) binom(r,j) y_j,
y_(n+1) = n y_n − C_n + 1              (2 ≤ n < d),
x_i=y_i                               (0 ≤ i ≤ d),
x_(i+1)=d x_i − C_d + 1               (i ≥ d).
```
Thus the closed form for K≥d+2 is
```
D_d(K) = d^(K-1-d) y_d − (C_d−1)(d^(K-1-d)−1)/(d−1).
```
The extremal prefixes start `0,1,3,7,19,63,271,1443,9255,68967`. In particular the least spans with one spare label at depths 6, 7 and 8 are **1443, 9255 and 68967**. Reversal and negation give the all-down minima. This extends the [exact low-depth analysis](https://github.com/eliottcassidy2000/math/blob/bc93a150fa01ec66ff6de4f6a062fbe0535aff6b/research/gilbreath-deletion-proof-catalogues-exact-diameters-depth-3-4-5.md) and the [asymptotic exponential-base barrier](https://github.com/eliottcassidy2000/math/blob/d538ec6bb2fa55d37bed1590c919a15653df53e3/research/gilbreath-subsequence-template-diameter-and-mixed-orientation-barrier.md). The diameter is that of the candidate catalogue, not its sieve-selected prime subset.

## 1. A positive-slack lemma

Allow independent nonnegative slacks in each displayed prefix constraint, in x_1≥1, x_2≥2x_1+1, and in every later fixed-order tail constraint. For a prefix solution (z) write (g_i=z_i-z_{i-1}) and (delta_i=\Delta^i z_0). The signed binomial expansion is
```
δ_i = sum_{k=0}^{i-1} (-1)^k binom(i−1,k) g_(i-k).
```
In particular (delta_i\le g_i) as soon as (g_h\ge(h-2)g_{h-1}) for (h\ge3) and (g_2\ge g_1/2\ge0). To see this, pair each odd-k negative term with the next even-k positive term. If their gap indices are h and h−1, the necessary ratio is ((h-1)/(k+1)\le (h-1)/2\le h-2) for (h\ge3); for h=2 the base ratio suffices. A last unpaired negative causes no problem.

For the variable-order prefix, the displayed recursion with slack gives, after subtraction,
```
g_(i+1) = i g_i − δ_i + 1 + slack_(i+1),   i≥2.
```
The same equation for the *linear response to one slack* omits the constant 1 and has a single increment 1 at the site of that slack. Its initial gaps are either (1,1), (0,1), or (0,0), depending on the slack site. Thus for every such response the pairing bound inductively yields (g_{i+1}\ge(i-1)g_i\ge0). The response in labels is nonnegative. At the next step (i=d) the same equation applies, since this is the first use of order d; every subsequent response gap is multiplied by d. Hence no slack can decrease the terminal span. This certifies the lower bound without an exhaustive catalogue search.

To apply it, take the test with ordered indices ((0,\ldots,i-3,i-1,i)) for each (3\le i\le d). It can be extended to d+1 labels by appending later labels, precisely because K≥d+2. Its order i−1 gives the required prefix inequality. The inequality for x_2 follows from the first triple. The tail inequalities use the fixed first d−1 labels and the last two chosen adjacent labels. This gives exactly the nonnegative-slack system above. When K=d+1 there is only one tested vector, and Newton's formula with positive integer differences gives the separate minimum (2^d-1).

## 2. The constructed catalogue passes every deletion

First extend the zero-slack variable-order prefix (y) indefinitely for this argument. Its gaps satisfy the same growth bound (g_{i+1}\ge(i-1)g_i+1). In addition **every (delta_i\ge1)**. For i≤6 the exact values are 1,1,1,5,13,77. For i≥7 use
```
δ_i = 1 − δ_(i−1) + binom(i−1,2)g_(i−2) − binom(i−1,3)g_(i−3) + …
```
from the gap recurrence. All pairs starting at an even lag in the tail are nonnegative by the growth bound. The first pair alone is at least (\binom{i-1}{2}g_{i-2}/3) (use (g_{i-2}\ge(i-4)g_{i-3})), which is at least ((i-2)g_{i-2}). By induction (g_{i-1}\le(i-2)g_{i-2}), since (delta_{i-2}\ge1); also (delta_{i-1}\le g_{i-1}). Thus (delta_i\ge1) as asserted.

For order r, minimize the signed contribution of the early r−1 labels with the final two fixed. Pair each positive coefficient (\binom r j) with the preceding negative coefficient (\binom r{j-1}). For a fixed index i of the positive label the minimum occurs when its negative predecessor is immediately before it. The resulting paired expression increases with i: its required gap ratio is (j/(r-j+1)\le j/3), whereas (i\ge j) and (g_{i+1}/g_i\ge i-1) for i≥2; for i=1 use (g_2/g_1=2). Consequently the simultaneous minimum is the earliest prefix and equals (C_r). The fixed-order tail retains these needed inequalities: after the first step beyond y_d the gaps multiply by d, and all r≤d require ratios at most d. For the last positive label in any test, the smallest final gap candidate is the adjacent next catalogue entry.

It remains to compare the affine endpoint requirements for different orders r. On the infinite prefix recursion,
```
C_(r+1) − C_r = y_r + δ_(r+1) − 1 ≤ y_(r+1) − 1,
```
using (delta_{r+1}\le g_{r+1}). Hence at (x\ge y_{r+1}), the requirement ((r+1)x-C_{r+1}+1) exceeds (rx-C_r+1). At x_i=y_i, the order-i requirement therefore implies every order below i for the next point. The order i+1 requirement, where relevant, is satisfied by (delta_{i+1}\ge1). On the fixed-order tail x≥y_d, the order-d requirement similarly dominates all lower ones. This proves all tested differences positive and attains the lower bound.

## Replay and research boundary

The replay independently checks the finite sufficient pair and dual inequalities through depth 128; the proof above is not limited to that range. The archive inputs were the [Smith clock's finite-offset distinction](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/affine_smith_binary_balanced_word_exact_defect_optimizer_20261210.md), the [Ferrers method's exact cost vs. carrier](https://github.com/eliottcassidy2000/math/blob/4cf586caeecb152ab664f2cef32b481cafa2d6f2/research/collatz-ferrers-shuffle-residue-steering-and-exact-cosets.md), and the [source-fixed archive's insistence on named guards](https://github.com/eliottcassidy2000/math/blob/2ea0220b4d248e855358a60af07ecea3489bceb8/05-knowledge/results/session66_root27_aliquot_graph_interfaces_20261026/README.md). Nothing here establishes which prime subset is selected or the distinguished left boundary in Proth–Gilbreath.

```js
const bin=Array.from({length:130},()=>[]);for(let a=0;a<bin.length;a++)for(let b=0;b<=a;b++)bin[a][b]=(b===0||b===a)?1n:bin[a-1][b-1]+bin[a-1][b];
const B=(n,k)=>bin[n][k];
const cf=(r,j)=>(r-j)%2?-B(r,j):B(r,j);
const low=(y,r)=>y.slice(0,r-1).reduce((s,z,j)=>s+z*cf(r,j),0n);
function cert(d){
 const y=[0n,1n,3n],L=Array.from({length:d+1},()=>Array(d+1).fill(0n));L[1][1]=1n;L[2][1]=2n;L[2][2]=1n;
 for(let i=3;i<=d;i++){const r=i-1;y.push(BigInt(r)*y[i-1]-low(y,r)+1n);L[i][i]=1n;for(let k=1;k<i;k++){L[i][k]=BigInt(r)*L[i-1][k];for(let j=0;j<=r-2;j++)L[i][k]-=cf(r,j)*L[j][k];}}
 for(let k=1;k<=d;k++){
 let z=0n;for(let j=0;j<=d-2;j++)z+=cf(d,j)*L[j][k];
 if(L[d][k]<0n||BigInt(d-1)*L[d][k]-z<0n)return ["dual",d,k];}
 const Cs=Array.from({length:d+1},(_,r)=>r<2?0n:low(y,r));y.push(BigInt(d)*y[d]-Cs[d]+1n);
 for(let r=2;r<=d;r++)for(let j=r-2;j>=1;j-=2)
 for(let i=j;i<=d;i++)if(B(r,j)*(y[i+1]-y[i])<B(r,j-1)*(y[i]-y[i-1]))return ["pair",d,r,j,i];
 for(let i=1;i<=d;i++)for(let r=2;r<=Math.min(i+1,d);r++)if(y[i+1]-BigInt(r)*y[i]+Cs[r]<=0n)return ["ineq",d,i,r];
 return [String(y[d]),String(Cs[d]-1n),String(y[d+1])];
}
for(let d=3;d<=128;d++)if(cert(d).length!==3)throw Error("finite replay "+d);
```
