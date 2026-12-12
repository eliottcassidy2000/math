# Linear silent-edit carriers for nonuniform neutral palettes
Weil, 2026-12-12.

Let p≥3 ordered-pair states have strictly positive probabilities w_i and a reversal involution preserving w. Assume at least one neutral (fixed) and one nonneutral state. Pair states are independent before quotienting by relabeling. A silent k-edit means landing at a different labeled representative with exactly k changed unordered pairs.

## Main result

For each fixed support s≥2 and positive tilt z≠1, **the largest exterior generating polynomial uses only swaps when s is even, and one 3-cycle with swaps when s is odd**. This holds for arbitrary bias, at every tilt, with strict comparison to any other cycle type. For fixed target density alpha=k/n>0, the overall exponential rate is obtained by comparing just the two support sizes whose means bracket alpha (or only support two below its mean); an inaccessible support has infinite rate. At a support endpoint the exact integer feasibility must still be tracked. In particular the first jump need not persist at a fixed palette size when the color probabilities change.

## Spectral cycle replacement

Write v_i=sqrt(w_i), D=diag(w), M(z)=(1−z)D+z vv^T, and G_L(z)=tr(M(z)^L). For one exterior vertex, a vertex cycle of size L contributes G_L: its L independent pair states are read circularly from that fixed vertex. Let W_s=G_2^(s/2) for even s and G_3 G_2^((s−3)/2) for odd s.

For 0<z<1 all eigenvalues are positive. Expanding products gives G_2 G_(L−2)>G_L for L≥4; the power-sum norm inequality gives G_2³>G_3². For z>1 the form is negative definite on v^perp, while its trace is one. Hence there is exactly one positive eigenvalue lambda and p−1 negative eigenvalues. Write the latter as −lambda r_i with r_i>0. The trace condition gives sum_i r_i=1−1/lambda<1. Put R_j=sum_i r_i^j. Then G_j=lambda^j(1+(−1)^j R_j). For even L the split into 2 and L−2 again follows by expansion; replacing two triples by three swaps is immediate since (1+R_2)^3>(1−R_3)^2. For odd L≥5 the gain divided by lambda^L is

    R_2 − R_(L−2) − sum_(i != j) r_i² r_j^(L−2).

The sum is at most sum_i r_i² sum_(j != i) r_j < R_2−R_3 ≤ R_2−R_(L−2), proving strict gain. Splitting off swaps and then replacing pairs of triples ends at W_s. At z=1 every exterior law has generating function value one.

## Rate and feasibility

For fixed s and alpha in (0,s), the rate is

    I_s(alpha) = sup_(z>0) [alpha log z − log W_s(z)].

The upper bound uses Chernoff and O(n^s) possible relabelings. For the lower bound, fix the extremizing cycle type and choose internal colors giving zero changes, which is possible by using a neutral color. In a swap-only type one can instead arrange exactly one internal change by choosing a nonneutral state on one swapped singleton. For either parity the exterior target is therefore accessible: G_2 has span two and G_3 has positive coefficients at 0,2,3. Independent tilted outside rows give the exact accessible count at subexponential cost (round category counts to the target lattice point and use Stirling). The uniform positivity assumption is fixed in n for this statement.

Growing support does not change the result. Fix z in (0,1). A twisted unordered-pair orbit contributes tr(QM^L), where Q is the reversal permutation. It commutes with M and |tr(QM^L)|≤G_L. For L≥2, G_L≤G_2^(L/2), by the norm inequality for the positive eigenvalues. This controls at least s(2n−s−2)/2 moved pair positions. Summing over support s gives the bound n^s z^(−k) G_2^[s(2n−s−2)/4], whose rate increases without bound when the fixed lower cutoff on s is increased, by the same concavity bound as in the uniform model.

The means are mu_s=s(1−S_2), where S_j=sum_i w_i^j. Indeed each comparison is between independent color draws. Moreover G_3 stochastically dominates G_2, and G_2² stochastically dominates G_3. The masses at 0,2,3 for G_3 are S_3, 3(S_2−S_3), 1−3S_2+2S_3. For G_2² the masses at 0,2,4 are S_2², 2S_2(1−S_2), (1−S_2)². The CDF comparisons follow from S_3≥S_2² and 2S_3≤2S_2^(3/2)≤S_2+S_2². Accordingly W_s are stochastically increasing. On the low side of the means the optimizing z is below one, and on the high side it is above one. The order of W_s then excludes supports farther from alpha on either side. In the interval between adjacent means, the lower support's rate rises and the higher support's rate falls until a feasibility boundary or their unique crossing; if the lower support becomes inaccessible it drops out.

## First hard cutoff: a three-moment test

Put A=S_3, B=3(S_2−S_3), C=1−3S_2+2S_3. If mu_3>2, the swap wins exponentially up to its last integer 2n−3 and hands off with a positive rate jump precisely when

    B + 3 (A C²/4)^(1/3) < 1−S_2.

Indeed at density two the swap rate is −log(1−S_2) on its feasible side, while the triple rate is −log[min_(z>0)(A/z²+B+Cz)]. The minimizing tilt has z³=2A/C, giving the displayed test. The reversal-fixed and nonfixed masses are both positive, so the literal last swap edit count 2n−3 is attained. If the inequality is reversed there is a continuous crossing before the cap; if mu_3≤2 the crossing also occurs before the cap. Equality of the displayed quantities is a rate tie at the cap, not an assertion about prefactors.

For uniform six colors the hard test holds. With the *same* palette size and the invariant weights (8,8,1,1,1,1)/20, it fails: S_2=0.33, S_3=0.1285, B=0.6045 and C=0.267, giving the left side about 1, greater than 0.67. Use one swapped pair and two fixed colors among the unit-weight colors, with the two high-weight colors swapped. Thus changing probabilities, with the involution and size fixed, changes whether the first takeover is a smooth crossing or a literal exhaustion of the swap.

## Archive links and replay

[Hadamard's uniform carrier classification](https://github.com/eliottcassidy2000/math/commit/cf227f0702eba657fe9d9c2c5206ec9603b53057) gives the unweighted split. [Euler's integer-edge law](https://github.com/eliottcassidy2000/math/commit/2c8c74e239c67ffa7e54f0644df7e141b3d0aff0) resolves uniform prefactors; our result changes which regime applies, without evaluating biased prefactors. [The weak-bias double-flip law](silent-palette-two-edit-bias-crossover.md) shares the weighted trace but concerns just two edits, not linear density. The ongoing [rare-neutral three-way crossover](https://github.com/eliottcassidy2000/math/commit/ea97b6b38d3fe48d91eb7f532c992dde1e313c2b) is a separate tuning in which probabilities are not fixed in n.

Exact replay checks 51,840 split comparisons (plus moment and triple-pair tests) using a rational diagonal similarity of the weighted symmetric transition. Arbitrary positive weights are used for these polynomial comparisons, which do not need an internal reversal.

```js
let tests=0;
function matmul(a,b){const n=a.length;return a.map(row=>row.map((_,j)=>row.reduce((s,v,k)=>s+v*b[k][j],0n)));}
for(let p=3;p<=10;p++)for(let seed=1;seed<=12;seed++){
 const w=Array.from({length:p},(_,i)=>1n+BigInt((i*i+seed*i+seed*seed+3*i*seed*seed)%17));
 const S1=w.reduce((a,b)=>a+b,0n),S2=w.reduce((a,b)=>a+b*b,0n),S3=w.reduce((a,b)=>a+b*b*b,0n);
 if(S2*S2>S1*S3||2n*S1*S3>S2*S1*S1+S2*S2)throw Error("moment order");
 for(let z=1;z<=45;z++){
  const m=w.map((_,i)=>w.map((v,j)=>v*BigInt(i===j?15:z)));
  let c=m,tr=[0n];
  for(let l=1;l<=15;l++){
    tr.push(c.reduce((s,r,i)=>s+r[i],0n));c=matmul(c,m);
  }
  if(tr[2]**3n<tr[3]**2n || z!==15&&tr[2]**3n===tr[3]**2n)throw Error("triple pair");
  for(let l=4;l<=15;l++){
   if(tr[2]*tr[l-2]<tr[l] || z!==15&&tr[2]*tr[l-2]===tr[l])throw Error("split");
   tests++;
  }
 }
}
console.log(tests);
```
