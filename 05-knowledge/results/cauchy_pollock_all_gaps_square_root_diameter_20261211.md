# Square-root diameter for every exact five-slot tetrahedral gap

**Theorem.** For every positive integer \(G\) there are two disjoint five-element sets \(A,B\) of positive indices with equal first and second moments and
\[
 \sum_{a\in A}T(a)-\sum_{b\in B}T(b)=G,\qquad T(x)=(x^3-x)/6.
\]
Their union has diameter \(W\le 17\sqrt G+O(1)\), with an absolute additive constant. There is a marked matching of the five slots with total displacement at most 16 and maximum displacement at most 7. A common translation preserves the exact gap. This compresses Hadamard's [all-gap strict-slot construction](hadamard_pollock_all_gaps_five_strict_moment_swaps_20261211.md), whose general affine suffixes have diameter \(O(G)\). It does not give an absolute-height selector or prove Pollock.

## Two quadratic lanes

In both lanes put \((t-2,t+2)\) in \(A\) and \((t-1,t+1)\) in \(B\). These pairs have the same sum, an \(A-B\) second-moment difference of \(6\), and an exact tetrahedral difference of \(3t\). Use the following ordered triple extensions:
\[
\begin{array}{c|c|c|c|c}
 &A\text{ triple}&B\text{ triple}&F(u)\text{, triple gap}&
 \text{prescribed residue of }u\\
\mathrm I&(u+1,2u+1,1)&(u+3,2u,0)&u^2-3u-4&
 1\ (G\equiv0),\quad 0\ (G\equiv2)\\
\mathrm {II}&(5u-1,7u+5,2)&(5u+6,7u,0)&35u^2-14&
 0\ (G\equiv1)
\end{array}
\]
All residues are modulo three. The triple sums match, and the \(A-B\) second-moment difference is \(-6\) in each row. Indeed, start with \(B=(x,y,0)\), move along \((r,s,-r-s)\), and impose \(rx+sy=-3-r^2-rs-s^2\). The two rows use \((r,s)=(-2,1)\) and \((-7,5)\). Substitution in the cubics gives the displayed \(F(u)\). In particular the two constants give different nonzero residues: \(-4\equiv2\) and \(-14\equiv1\).

Let \(\rho\) be the positive root of \(F(\rho)=G\). Pick the least integer \(u\) in the required residue class with \(u\ge\max(4,\rho+1)\), and set \(t=(G-F(u))/3\). In row I, \(\rho>4\). Since \(u-\rho\ge1\), \(F(u)-G\ge 2\rho-2>6\), hence \(t\le-3\). In row II, the bound \(F(u)-G\ge35(2\rho+1)>6\) gives the same. The four pair labels are distinct and negative. The six triple labels are successively
\[
 0<1<u+1<u+3<2u<2u+1
\quad\text{or}\quad
 0<2<5u-1<5u+6<7u<7u+5.
\]
The first inequalities use \(u\ge5\), automatic in row I, and the second use \(u\ge4\). Thus all ten vertices are distinct, without an exceptional-small-gap search. Translate to put the smallest index at 2, so all tetrahedral summands are positive.

For large \(G\), \(d=u-\rho\in[1,4)\). If \(F(u)=a u^2+b u+c\), then
\[
 -t = [2a\rho d+ad^2+bd]/3\le (8a/3)\rho+O(1).
\]
The lengths are \(-t+2u+3\) and \(-t+7u+7\), respectively. The asymptotic coefficients are therefore at most \(14/3\) and \(301/(3\sqrt{35})<17\). Enlarging the absolute additive constant handles the finite small-\(G\) range. The marked matching in the display uses total displacement \(6\) or \(16\) and maximum displacement \(2\) or \(7\).

## A lower bound for bounded-displacement methods

For any moment-matched five-slot swap of union diameter \(W\), put its combined support in \([0,W]\) by translation and choose any matching between the two sides. Subtract a quadratic from the cubic to replace \(x^3\) by
\[
 f(x)=x^3-\tfrac32Wx^2+\tfrac38W^2x.
\]
This does not change the signed sum. Since \(\sup_{[0,W]}|f'(x)|=3W^2/8\), the mean value bound yields
\[
 |G|\le \tfrac{W^2}{16}\sum_i|a_i-b_i|.
\]
Consequently bounded total transport forces \(W=\Omega(\sqrt G)\). More generally achieving \(W=O(G^{1/3})\) requires total transport \(\Omega(G^{1/3})\). This obstruction applies to every matched chart, not just the two displayed rows. It is not a square-root lower bound for unconstrained swaps.

For a height \(N\) and \(G\le N^{1/3}\), the same construction gives both exact totals within \(O(N^{2/3})\) of \(N\), with positive indices. Use the common mean of each five-slot set and translate it to within \(1/2\) of the real \(X>1\) with \(5T(X)=N\). For deviations \(z_i\) from the translated mean \(m\), the moment expansion is \(5T(m)+(m/2)\sum z_i^2+\sum z_i^3/6\). Here \(|z_i|\le W=O(N^{1/6})\); rounding the mean costs \(O(N^{2/3})\) and the two other terms cost at most \(O(N^{2/3})\). Neither endpoint is forced to equal \(N\). The useful remaining question is whether a dense existing pointwise chart has enough overlap with the lower endpoints of a compact swap bank to lock the exact height.

## Archive transfers and the tournament mark

- [THM-3591, arm-jet interpolation](https://github.com/eliottcassidy2000/math/commit/8bf3a46e292dbad74ba4569f5e8b85545071a02e): fix the componentwise sidecar before gluing. Here the needed marked second-moment values are \(+6\) and \(-6\); imposing the corresponding first-order equation leaves a quadratic read, not another cubic suffix. No Poisson-algebra claim is being transferred.
- [THM-4130, critical monodromy](https://github.com/eliottcassidy2000/math/commit/7ab6d686504894c545417bddcb37311cbeee0120): separate degree artifacts from actual critical loci. The analogous test here is much simpler: arrange the pair rail strictly below the triple rail, keeping a fixed order chamber rather than counting roots with coincident labels as witnesses.
- [THM-2033, confluent transitivity Vandermonde](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae): direct each of the 45 edges from the smaller coordinate to the larger on the ten marked slots. Distinctness is precisely the nonvanishing Vandermonde certificate. A simple wall crossing reverses the one comparison arc in the labeled tournament cube. The unmarked A000568 quotient sends every strict order to the same transitive class. Even the fixed *marked* chamber does not recover the gap: decrease \(t\) by one at fixed admissible \(u,t\) and all comparisons are unchanged while the signed gap decreases by three. The missing information is metric, not another choice of vertex permutation.

## Exact replay

This BigInt check covers \(1\) through \(20{,}000\), and 600 large values on and adjacent to squares or residue-lane roots. It tests both moments, strictness, marked cost, diameter bound with slack, and exact gaps under two translations. The unbounded theorem follows from the identities and inequalities above.

```js
function isqrt(n) {
  if (n < 2n) return n;
  let x=1n << BigInt(Math.ceil(n.toString(2).length/2));
  for (;;) {
    let y=(x+n/x)/2n;
    if(y>=x) return x;
    x=y;
  }
}
const mod3 = x => (x%3n+3n)%3n;
function witness(g) {
  const r=mod3(g), wide=r===1n;
  const F=u=>wide?35n*u*u-14n:u*u-3n*u-4n;
  const z=wide?isqrt((g+14n)/35n):(3n+isqrt(4n*g+25n))/2n;
  if(F(z)>g || F(z+1n)<=g) throw Error("root");
  let u=z+(F(z)===g?1n:2n);
  if(u<4n) u=4n;
  u+=mod3((r===0n?1n:0n)-u);
  if(mod3(g-F(u))) throw Error("residue");
  const t=(g-F(u))/3n;
  const a=wide?[5n*u-1n,7n*u+5n,2n,t-2n,t+2n]:[u+1n,2n*u+1n,1n,t-2n,t+2n];
  const b=wide?[5n*u+6n,7n*u,0n,t-1n,t+1n]:[u+3n,2n*u,0n,t-1n,t+1n];
  return [a,b];
}
const abs=x=>x<0n?-x:x, T=x=>(x*x*x-x)/6n;
const sum=(xs,f)=>xs.reduce((s,x)=>s+f(x),0n);
const gaps = Array.from({length:20000},(_,i)=>BigInt(i+1));
for(let k=1n;k<=100n;k++) {
  const x=10n**k;
  gaps.push(x-1n,x,x+1n,35n*x*x-15n,35n*x*x-14n,35n*x*x-13n);
}
for(const g of gaps){
  const [a,b]=witness(g), both=[...a,...b];
  if(new Set(both).size!==10) throw Error("collision");
  for(const j of [1n,2n]) if(sum(a,x=>x**j)!==sum(b,x=>x**j)) throw Error("moment");
  const cost=a.reduce((s,x,i)=>s+abs(x-b[i]),0n);
  if(cost>16n) throw Error("cost");
  const sorted=both.sort((x,y)=>x<y?-1:x>y?1:0);
  const w=sorted[9]-sorted[0], shift=2n-sorted[0];
  if(w>17n*isqrt(g)+1000n) throw Error("diameter");
  for(const q of [0n,shift,shift+10n**60n])
    if(sum(a,x=>T(x+q))-sum(b,x=>T(x+q))!==g) throw Error("gap");
}
console.log(gaps.length);
```
