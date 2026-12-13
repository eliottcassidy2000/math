# Erdős #422: pointwise jumps, two-parent drift, and a necessary cost of death

2026-12-13. [Erdős #422](https://www.erdosproblems.com/422) asks about infinitely many omitted values of Hofstadter Q; global existence is a separate question. Below Q(1)=Q(2)=1 and Q(n)=Q(i)+Q(j), with i=n-Q(n-1), j=n-Q(n-2). A legal prefix need not extend.

**Result.** On a global trajectory, Q(n)/n → 1/2 if and only if its single adjacent jumps are o(n). No control of all pairs in a macroscopic window is needed. More precisely, under this condition a fair two-parent walk gives an exact drift budget and a geometric rate bound: jumps O(n^a), 0<a<1, give discrepancy O(n^a), while bounded jumps give discrepancy O(log n). A legal row with Q(n)≥n needs an upward adjacent jump of at least n/3 among its last two jumps. None of these proves totality or infinite omissions for the actual trajectory.

## 1. Local proof of linear scaling

Write Δ_n=Q(n)-Q(n-1). For any legal row n≥3, every t<n obeys Q(t)≤t, since the row t+1 is legal (the initial ones also satisfy this). Thus
```
Q(n) ≤ i+j = 2n-Q(n-1)-Q(n-2),
3Q(n) ≤ 2n+2Δ_n+Δ_(n-1).
```
For n=3 take Δ_2=0. A terminal large row preventing the next row from being defined must have Q(n)>n (the other next-row address is positive because row n was legal). It therefore needs 2Δ_n+Δ_(n-1)≥n+3. Equality Q(n)=n already requires ≥n. This is a one-sided, finite, exact certificate.

Assume now Q is global and Δ_n=o(n). Let α=liminf Q(n)/n and β=limsup Q(n)/n. The inequality gives β≤2/3. If α=0, there are arbitrarily late strict record minima n of Q(n)/n. Both parents then have ratio at least Q(n)/n; dividing the recurrence by Q(n)>0 yields i+j≤n. But i+j=2n-Q(n-1)-Q(n-2)=(2-o(1))n along these records. Hence α>0.

At a subsequence with Q(n)/n→x, the jump hypothesis gives Q(n-1)/n,Q(n-2)/n→x and hence i/n,j/n→1-x≥1/3. Along a subsequence for β, the eventual upper bound Q(t)≤(β+ε)t gives β≤2β(1-β) on letting ε→0. Along a subsequence for α, the lower bound gives α≥2α(1-α). Since 0<α≤β, both equal 1/2. Conversely Q(n)=n/2+o(n) implies Δ_n=o(n) by subtraction.

This replaces the full macroscopic equicontinuity hypothesis by a single-edge estimate in [Littlewood's scaling reduction](https://github.com/eliottcassidy2000/math/commit/940fb635078bb829810622982f49e0ba3219ec46). It also tells [the directional repair test](https://github.com/eliottcassidy2000/math/commit/b22bae90b4b45b61a7f0146ebfd8a8f752083667) exactly when it may use positive speed: under global existence and o(n) jumps, cofinite range forces linear total downward variation. In particular, under those assumptions sublinear total downward variation implies positive lower density of omissions, not merely infinitely many.

## 2. Exact stopped drift, not just a worst-row bound

Put e(n)=Q(n)-n/2. The identical two-parent substitution gives
```
e(n) = (e(i)+e(j))/2 + Δ_n/2 + Δ_(n-1)/4.
```
The two addresses are chosen from the actual row, not from independently chosen dyadic charts. Let X start at n, choose i or j with probability 1/2 at each step, and stop at any fixed low cutoff B≥2 with first hit time τ. The addresses strictly decrease, so recursive substitution is exact:
```
e(n) = E[e(X_τ)] + E[sum_(t<τ) (Δ_(X_t)/2 + Δ_(X_t-1)/4)].
```
This works on every legal prefix and keeps cancellation between positive and negative jumps. On the global trajectory with Δ_n=o(n), take B large enough that both parents are at most 3n/4 above B. Define J(x)=max_{2≤k≤floor(x)} |Δ_k|. Then
```
|e(n)| ≤ max_(1≤k≤B)|e(k)| + (3/4) sum_(t≥0 : (3/4)^t n>B) J((3/4)^t n).
```
This proves the rates in the summary. It also permits sparse huge jumps to be charged by the *probability of visiting either marked row*, rather than by the worst jump in the whole scale: the exact coefficient of Δ_k in the stopped sum is half the visit probability of k plus a quarter of that of k+1, counting visits before τ. The unresolved test is to bound this occupation-weighted **signed** sum or the maximal single-edge jumps directly on the initial trajectory. A one-step bound at a fixed finite range is not an all-order estimate.

Atlas inputs: [compactness versus an exit](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/compactness-vs-construction), [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging), and [ordered residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision). The transfer is geometric charging along an actual decreasing address chain, with the two adjacent marks retained. This is not an assertion that global prefix legality has been proved.

## Replay of the two exact row tests

```js
const N=2**20,Q=new Int32Array(N+1);
Q[1]=Q[2]=1;
for(let n=3;n<=N;n++){
  const i=n-Q[n-1],j=n-Q[n-2];
  if(i<1||j<2||i>=n||j>=n) throw Error("illegal address at "+n);
  Q[n]=Q[i]+Q[j];
  const p=Q[n]-Q[n-1],q=Q[n-1]-Q[n-2],d=2*Q[n]-n;
  if(2*d!==(2*Q[i]-i)+(2*Q[j]-j)+2*p+q) throw Error("drift at "+n);
  if(3*Q[n]>2*n+2*p+q) throw Error("budget at "+n);
}
console.log(N-2,"rows");
```
