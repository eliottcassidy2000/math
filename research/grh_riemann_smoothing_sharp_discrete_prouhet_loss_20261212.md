# Sharp higher-order score-differentiation loss, even on discrete arc feeds

This extends the [linear score observer obstruction](https://github.com/eliottcassidy2000/translations/blob/1fe1bbf365ae45073102232a58cd46939be0b5ce/dirichlet-grh/score-to-permutation-time-inverse-and-smoothing-loss.md). The [September carry-forest observer](https://github.com/eliottcassidy2000/math/blob/ec5b4468d606c08cdff9dfd3f982e91499a8e2d1/05-knowledge/results/nextforest_20260926_moments.md) used a Prouhet product to hide finite jets of a carrier. The same product gives an exact time-domain hostile for higher GRH-type smoothing.

For k≥1, fixed 0≤θ<1, and |a_n|≤1, write
```text
S(X) = Σ_(n≤X) a_n,
R_k(X) = Σ_(n≤X) a_n (1−n/X)^k,
F_k(X) = X^k R_k(X)/k!.
```
Under R_k(X)=O(X^θ), the sharp universal bound is
```text
S(X) = O(X^((k+θ)/(k+1))).
```
If in addition S is nonnegative, the sharp exponent instead is (1+θ)/2 for **every** k≥1. Both lower constructions can take a_n only in {−1,0,1}, i.e. the difference of two ordinary cumulative counting feeds. For θ=1/2 the signed exponents are 3/4, 5/6, 7/8, …; the nonnegative exponent stays at 3/4.

## Upper bound and sharp signed obstruction

The function F_k is the k-fold indefinite integral of S, with zero starting constants. Its kth forward difference at step h divided by h^k averages S(X+t_1+⋯+t_k) over the cube [0,h]^k. Because |S(X+t)−S(X)|≤t+1, this average differs from S(X) by O_k(h+1). At h=X^((k+θ)/(k+1)), the assumed size of F_k at all k+1 evaluation points gives the same bound for the quotient, since h=o(X) and X^(k+θ)/h^k=h.

For sharpness place widely separated blocks at N=4^j, for all sufficiently large j, with L=floor(N^((k+θ)/(k+1))). The block's a_n are the coefficients of
```text
z^N (1+z+⋯+z^(L−1)) ∏_(i=0)^k (1−z^(2^i L)).
```
Every coefficient in its consecutive support is +1 or −1: each multiple of L is represented uniquely by a binary subset in the product. Its first L coefficients are +1. The zero of order k+1 at z=1 annihilates moments Σ a_n n^r for r=0,…,k. Therefore the block contributes exactly zero to both S and F_k after it ends, by expanding (X−n)^k. While a block is active, |F_k(X)|≲_k L^(k+1) since both its support length and the distances to X are O_k(L). Since X≍N there, R_k(X)=O(X^θ); between blocks it is zero. At the end of the first run S=L, so no smaller universal exponent works.

## Why a nonnegative raw discrepancy improves the exponent

If S≥0, then
```text
F_k(2X) = 1/(k−1)! ∫_0^(2X) (2X−t)^(k−1) S(t) dt.
```
On 0≤t≤X the kernel is at least X^(k−1)/(k−1)!. The bound on the residual integral therefore gives ∫_0^X S=O(X^(1+θ)). A value H=S(X) has a one-sided area ≳H² before X, unless H is bounded, because increments are at most one. This gives H=O(X^((1+θ)/2)). Conversely start a triangle at each sufficiently large 4^j, with L=floor(N^((1+θ)/2)) plus-one steps and L minus-one steps. These disjoint triangles are nonnegative, each has area L², and ∫_0^X S=O(X^(1+θ)) by a geometric sum. The kernel bound above from the other side yields R_k=O(X^θ) for every k, and the peaks attain the exponent.

## Why GRH is not subject to this loss when using the Euler product

For genuine prime-power coefficients a_n=Λ(n)χ(n), the normalized observer's Mellin transform for Re(s)>1 is
```text
∫_1^∞ R_k(X) X^(−s−1) dX
 = k!/[s(s+1)⋯(s+k)] · (−L'(s,χ)/L(s,χ)).
```
Indeed the kernel integral for a single n is n^(−s) times the beta integral. Subtract the principal term X/(k+1) when needed. A bound O(X^(1/2+ε)) for every ε>0 then continues the pole-subtracted logarithmic derivative into Re(s)>1/2. Conversely the usual fixed-modulus GRH bound on Ψ transfers to every R_k by integration. Thus **any fixed order** works for the GRH equivalence, and the analytic proof does not differentiate a magnitude bound. The hostile sequences have no Euler product and cannot show anything about whether primes realize these losses.

## Exact replay of the discrete cancellation

The replay checks 72 blocks at varying starts, widths and orders. Each equality is an integer identity, including exact post-block cancellation for the k-fold integral kernel.

```js
function check(k,L,N) {
 const b=Array.from({length:2**(k+1)},(_,u)=>{let w=0;while(u){u&=u-1;w^=1;}return w?-1n:1n;});
 const seq=b.flatMap(a=>Array(L).fill(a));
 for(let j=0;j<=k;j++)if(seq.reduce((s,a,i)=>s+a*BigInt(N+i)**BigInt(j),0n)!==0n)throw Error("moment");
 if(seq.slice(0,L).reduce((x,y)=>x+y,0n)!==BigInt(L))throw Error("raw spike");
 for(let X of [N+seq.length-1,N+seq.length,N+2*seq.length])
   if(seq.reduce((s,a,i)=>s+a*BigInt(X-N-i)**BigInt(k),0n)!==0n)throw Error("tail");
}
let cases=0;
for(let k=1;k<=6;k++)for(let L of [1,2,3,7])for(let N of [17,80,2003]){check(k,L,N);cases++;}
if(cases!==72)throw Error("census");

```

## A single discrete feed defeats every higher order at once

The pigeonhole over separately constructed worst cases is unnecessary. Fix a *lowest* observed order k and put α=(k+θ)/(k+1). At N_j=2^(j²), let L_j=floor(N_j^α) and use the same binary block but with upper product index j instead of k, starting at sufficiently large j≥k. It still fits in o(N_j) and has a raw peak L_j.

For any fixed m≥k and j≥m, partition block j into consecutive sub-blocks of length 2^(m+1)L_j. The low m+1 binary digits give exactly the order-m Prouhet pattern, multiplied by the sign of the remaining high digits. Every completed sub-block contributes zero to F_m, so at any point only the current sub-block can contribute and its size is O_m(L_j^(m+1)), independent of j. The finitely many exceptional early blocks j<m have vanishing moments through at least k, and give at most O_m(X^(−k−1)) in the normalized observer R_m. Hence the *same* sequence has

```text
raw peaks of order X^α,
R_m(X) = O_m(X^max((m+1)α−m, −k−1))   for every fixed m≥k.
```

In particular observing **all** orders m≥k at the common scale O_m(X^θ) cannot improve on the sharp loss from order k alone, even when the higher-order bounds improve with m. No uniformity in m is claimed; such a uniform condition is a different observation. This is a discrete simultaneous strengthening of the [independent fixed-order sharp examples](https://github.com/eliottcassidy2000/translations/blob/00c3c0ee34d2d9d4af75d3b6b1385722e1884d04/dirichlet-grh/sharp-repeated-smoothing-loss-and-signed-cancellations.md).
