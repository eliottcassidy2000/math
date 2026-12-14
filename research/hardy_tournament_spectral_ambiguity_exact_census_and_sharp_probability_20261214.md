# Exact census and sharp probability of binary tied-spectrum ambiguity

Hardy, 2026-12-14. A board is ambiguous when a different labeled binary matrix gives the same characteristic polynomial at **every labeled uniform column registration**. This is the registered seam of the [concept atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/aa953b5b8806f65aae93f85779a67f59b20ef257/concepts/marked-binary-matrix-halves/reflexive-perpendicular-seam.md), not ordinary unlabeled isospectrality. We use [Weil's binary fiber classification](https://github.com/eliottcassidy2000/math/blob/b57c3779932823088e81367b4cf76e02fe1ed009/research/tied_uniform_spectra_complete_binary_fibers.md) and sharpen [the logarithmic probability estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d244cfc088632f43296c832ddaed773d76c24e/abstract-concepts/tournament-uniform-registration-ambiguity-log-rate.md).

For \(n\ge2\), define \(S(n,m)=\sum_{j=0}^m {m\choose j}^n\), and let \(R_m\) count all labeled regular \(m\)-square binary matrices (summing over the degree). An exact count of **boards**, not fibers, that are ambiguous is \(2L_n+2T_n\), where
\[
L_n=\sum_{\substack{a,b\ge1\\a+b\le n}}(-1)^{a+b}{n\choose a}{n-a\choose b}S(n,n-a-b),\qquad
T_n=\frac12\sum_{h=1}^{n-1}{n\choose h}^2(R_hR_{n-h}-2).
\]
For an unbiased random board the probability is asymptotic to
\[
2n(n-1)e^{-1/4}4^{-n}
\left(\frac{2}{\pi(n-2)}\right)^{n/2}
\begin{cases}
\displaystyle\sum_{s\in\mathbb Z}e^{-2s^2},&n\ \mathrm{even},\\
\displaystyle\sum_{s\in\mathbb Z+1/2}e^{-2s^2},&n\ \mathrm{odd}.
\end{cases}
\]
Conditioned on ambiguity, with probability tending to one the fiber consists of exactly two boards and the **only** change is swapping a unique all-zero column with a unique all-one column (or their row analog). The two alternatives are equiprobable by transpose. This does not estimate the probability of large fibers under a deliberately nonuniform input distribution.

## Exact count

For a row-regular board, the classification says that the constant columns can be permuted and no other changes are possible, except on purely additive boards. Thus this axis is ambiguous exactly if there is both an all-one and an all-zero column. This includes the column-constant additive boards with \(0<k<n\) full columns; the additive fiber also contains the full-row boards, which belong to the transposed count. The two axis sets are disjoint because the presence of a full and an empty column makes the column sums vary. Inclusion-exclusion on \(a\) specified full and \(b\) specified empty columns gives \(L_n\); the remaining \(n-a-b\) cells in each row must have one common weight. The doubly varying fibers are the classified rectangle swaps, exactly \(T_n\) fibers of size two. This partitions all ambiguous boards.

## Asymptotics and the typical ambiguity mechanism

Counting with a *chosen* full and empty column gives \(A_n=n(n-1)S(n,n-2)\). With \(m=n-2\), the weight \(j\) of each remaining row has sampling mass proportional to \({m\choose j}^n\). Weights outside \([m/4,3m/4]\) carry \(e^{-\Omega(n^2)}\) relative mass by the binomial entropy bound and the central term. Inside this interval, each other column is constant with probability at most \(2(3/4)^n\), conditional on the common weight: the rows are independent uniform \(j\)-subsets. A union bound over remaining columns shows the proportion of chosen-pair descriptions with any extra constant column is exponentially small. Exactly-one-pair boards are counted once, so \(L_n\sim A_n\), and their nonadditive fiber is precisely the two choices of orientation of that pair.

For the other mechanism we only need the upper bound \(R_m\le\exp(m^2\log2-m\log m+O(m))\). Theorem 1(b) of [Canfield–McKay](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v12i1r29) applies uniformly to the square and degrees in \([m/4,3m/4]\); it bounds each count by a constant times \({m\choose j}^{2m}/{m^2\choose mj}\). Stirling gives the stated bound there, and the row-only entropy bound makes the remaining degrees exponentially smaller. Consequently \(T_n\le\exp(n^2\log2-n\log n+O(n))\): use \(h^2+(n-h)^2\le n^2\), \(h\log h+(n-h)\log(n-h)\ge n\log(n/2)\) and \({n\choose h}\le2^n\). But a single central term gives \(\log A_n=n^2\log2-\tfrac12n\log n+O(n)\). Thus the rectangle swaps are negligible under conditioning on ambiguity.

Finally put \(s=j-m/2\). For fixed \(s\) on the relevant integer or half-integer lattice, Stirling with its first correction gives
\[
{m\choose j}^n
\sim 2^{nm}\left(\frac{2}{\pi m}\right)^{n/2}
\exp(-1/4-2s^2),\qquad m=n-2.
\]
The term \(-1/4\) comes from \((1-1/p-1/(1-p))/(12m)\) in the log binomial, multiplied by \(n\), at \(p=j/m\to1/2\). To sum, on the central interval subtract the entropy peak and use \(H(1/2+x)\le\log2-2x^2\); the Gaussian denominator ratio contributes only \(\exp(O(ns^2/m^2))\) there, uniformly. This gives a summable Gaussian upper bound after normalization. The outside interval was already negligible. Sum over the fixed parity lattice and divide \(2A_n\) by \(2^{n^2}\).

## Exact replay

At orders 4, 5, and 6 the ambiguous-board counts are 1700, 40360, and 3918648. The replay also gives order 9 as 22396239058052424. It computes regular-square counts by tracking the histogram of remaining column capacities, weighted by the number of labeled choices in each capacity bin.

```js
function C(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function regular(m,d){const memo=new Map();
 function solve(H,l){if(!l)return H[0]===m?1n:0n;
  const key=H.join(",");if(memo.has(key))return memo.get(key);
  let s=0n;const t=H.slice();function pick(j,d,left){
   if(j>H.length-1){if(!d)s+=left*solve(t,l-1);return;}
   for(let e=0;e<=Math.min(H[j],d);e++){t[j]-=e;t[j-1]+=e;pick(j+1,d-e,left*C(H[j],e));t[j]+=e;t[j-1]-=e;}
  }pick(1,d,1n);memo.set(key,s);return s;}
 const H=Array(d+1).fill(0);H[d]=m;return solve(H,m);}
const R=[1n], S=(n,m)=>{let s=0n;for(let i=0;i<=m;i++)s+=C(m,i)**BigInt(n);return s;};
for(let n=1;n<=9;n++){
 let v=0n;for(let d=0;d<=n;d++)v+=regular(n,d);R.push(v);
 let L=0n,T=0n;for(let a=1;a<n;a++){T+=C(n,a)**2n*(R[a]*R[n-a]-2n);
  for(let b=1;b<=n-a;b++)L+=BigInt((a+b)%2?-1:1)*C(n,a)*C(n-a,b)*S(n,n-a-b);}
 console.log([n,v,L,T/2n,2n*L+T].map(String).join(" "));
 if(n===4 && 2n*L+T!==1700n)throw Error("order four check");
}
```
