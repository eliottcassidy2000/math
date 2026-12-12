# Exact noisy quartet budgets at every distance for all n>=624

For n nonroot labels, N=binom(n,2), and every 2<=d<=2(n-2), the minimum number of legal signed rooted quartet probes at distance d is **ceil(dN/2)** for all n>=624. The same holds at n>=238 in the residues n=0,1 mod 4 (the first such orders being 240 and 241). The result protects arbitrary comparison-bit assignments up to common reversal. It makes no assertion about d=1 or the remaining finite middle cases.

The lower bound holds even in the total-order fiber: an adjacent swap changes just one comparison variable, so every comparison must have degree at least d in the probe graph. The proof of the matching upper bound closes the increasing middle band rather than keeping d fixed. Use the [Hamilton decomposition theorem for line graphs](https://arxiv.org/abs/2012.00988), as in the [even-distance construction](https://github.com/eliottcassidy2000/math/commit/a9c7276dfc87344a4029887e1eb290fb372ab28b): K_n is even-regular Hamiltonian when n is odd, and when n is even it contains a Hamiltonian cubic factor (a Hamilton cycle with the antipodal matching). Thus the comparison graph L(K_n) decomposes into R=n-2 edge-disjoint Hamilton cycles. Any d/2 such cycles attain an even d.

## One reference cycle leaves only quadratically many relevant cuts

Let d=2k+1 be odd. On one reserved cycle C0 take a perfect matching if N is even, or an edge cover of (N+1)/2 edges with one vertex of degree two and all others of degree one if N is odd. Add k of the other Hamilton cycles, fixing the first selected one C1. The resulting graph will have minimum degree d and the desired number of edges. A nontrivial cut fails only if every selected Hamilton cycle crosses it exactly twice and the reserved edge cover does not cross it. By the minimum-degree bound, any cut whose smaller side has a<=d comparisons already has at least a(d-a+1)>=d crossing edges. A remaining candidate must in particular be an interval cut of C1. Such a cut is determined by two boundary edges on C1; there are at most binom(N,2).

For one candidate with d<a<=N/2, the full line graph has at least n a(1-a/N)>=n a/2 crossing edges. This follows from Laplacian gap n, e.g. from the unsigned label-comparison incidence matrix B with BB^T=(n-2)I+J and B^TB=2I+A(L(K_n)). If x of the R Hamilton cycles cross the cut more than twice, the complete cut has at most 2(R-x)+2ax edges, since a Hamilton cycle has degree two. Consequently
```
x >= n/4 - (3n/4-2)/(a-1)
  >= n/4 - (3n/4-2)/d.
```
C1 is not among these x; reserving C0 loses at most one. Thus b=ceil((n*d-3*n+8)/(4*d))-1 of the n-4 available cycles hit this candidate by crossing at least four times. A hit guarantees distance at least d without any help from the edge cover.

Sampling s=k-1 extra Hamilton cycles without replacement, the expected number of unresolved candidates is at most
```
binom(N,2) * binom(n-4-b,s) / binom(n-4,s).
```
A value strictly below one gives the desired bank. This can be derandomized greedily: every remaining candidate still has at least b hitting cycles among those not yet selected, because selection would already have eliminated it. At each step choose the cycle deleting the most remaining interval cuts. The finite population bound is the same product guarantee for the number left. Given the Hamilton decomposition, no exponential cut search is needed.

## Overlap with the low band, including the finite audit

Use the [Walecki contact construction](https://github.com/eliottcassidy2000/math/commit/773ba4baf6408473b16fbb69c9c2cf8fd45c0982) for all odd d up through h+1 when h=floor(n/2) is even, and through floor((h+1)/2) when h is odd. Only the first odd d past that band needs to be checked in the bound: both b and s are nondecreasing thereafter. In particular every candidate d outside the low band is larger than n/4.

For n>=768 and d>n/4, b>=n/4-4, so the proportion hit is at least (n/4-4)/(n-4)>=0.24. The expected number unresolved is bounded by (n^4/8)(19/25)^(n/8-3/2), which is strictly below one at n=768 and decreases thereafter (differentiate its logarithm). The exact binomial test below then covers all 624<=n<768. In residues 0,1 it also covers the earlier interval starting at n=238. This is an integer inequality audit, not a search over banks or an extrapolation from finite cuts.

```js
function binom(n,k){if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;}
function bound(n){
 const h=n>>1, low=h%2?(h+1)>>1:h+1, d=low+(low%2?2:1), s=(d-3)>>1;
 const b=Math.ceil((n*d-3*n+8)/(4*d))-1;
 const N=n*(n-1)/2, total=binom(n-4,s), bad=binom(n-4-b,s), cuts=BigInt(N*(N-1)/2);
 return {n,d,s,b,ok:bad*cuts<total};
}
let fail0=0,fail1=0;
for(let n=22;n<768;n++){const r=bound(n);if(!r.ok){if(n%4<=1)fail0=n;else fail1=n;}}
if(fail0!==237||fail1!==623)throw Error('threshold');
console.log({fail0,fail1,first768:bound(768),after0:bound(fail0+4),after1:bound(fail1+4)});
```
