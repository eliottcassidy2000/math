# Exact selected-bank extraction bound from the stopped mismatch-area quantile

The [stopped-cylinder entropy transport](https://github.com/eliottcassidy2000/each-problem/commit/d56f0a770c1379d3aee7e2512feca54eb0aafd2d) gives a useful selection cost rather than assuming a permanent bank is typical. We can make the bound explicit as a finite quantile, and combine it with the [first-odd rather than last-odd allocation](https://github.com/eliottcassidy2000/each-problem/commit/4aa1c3646bd5d3465505453e2ec0e15d7b329a3d).

## Capacity without an additive rare-event floor

Take a weighted selected bank of increasing pairs x,x+Δ≤X, weights ≤1, total weight W. Let G be its allowed gap set, N_Δ=X−Δ. Fix ordinary stopping cap n and mismatch cap m. Put
 B=Σ_(Δ∈G)(N_Δ+2^n), p=W/B.
For each fixed gap, every stopped Haar leaf of depth L≤n has physical capacity ≤ceil(N_Δ/2^L) ≤ (N_Δ+2^n)2^(-L). Complete the observed mismatch signs to m by independent fair padding, identically on selected and Haar paths. By the predictable sign lemma the Haar completed vector is uniform on {±1}^m. Push the capacity inequality through padding and sum over gaps. Each completed sign word has selected *weight* at most B/2^m.

Thus the normalized selected sign law is dominated pointwise by 1/p times the uniform reference law. No additive TV error is used. If all selected pairs have observed area at least a, their padded area must also be at least a, and necessarily
 W ≤ B Pr(A_m≥a).
Equivalently, when W exceeds this right side, at least one actual pair in the selected bank has area <a. This is a deterministic extraction criterion in terms of **bank mass**, even when the bank was selected after seeing bits. It does not prove that a permanent bank has that mass or shallow stops.

The exact maximum mean under the density cap, before using any other structure of the selected bank, is the average of the top p fraction of the fair-walk area distribution (with a fractional atom if necessary). To see this, shift any weight below the cutoff to an unfilled strictly larger atom until the cap is saturated. The upper envelope is sharp over arbitrary sign reweightings, not a claim of attainment by actual integer starts.

## Smaller odd-run tariff
For a matching run with t odd inputs, the j-th odd weight is bounded by V·2^(−t)(2/3)^j. Retaining its first k gives remaining ≤V/(2·3^k): put u=t−k≥1, and maximize 3(2^(-u)−3^(-u))=1/2 at u=1. If k=t, the remainder is zero. This allows the explicit budget
 s ≤ m + (m+1)max(0,ceil(log_3(2X(m+1)/Δ))) + A_obs.
Indeed choose k=min(t,K+|h_j|) per run, using V≤2X3^|h_j|; every remaining run charge is ≤Δ/[2(m+1)]. Retaining all odd mismatches is a convenient bound, and the actual combined sorting in the first-odd note can only reduce it.

If gaps are ≥cX in the selected bank, define S_0=m+(m+1)ceil(log_3(2(m+1)/c)). Suppose the population hypothesis imposes a necessary retained count >s_* uniformly over that bank. Then each selected pair has A_obs>s_*−S_0, and W≤B Pr(A_m>s_*−S_0). This is a concrete count obstruction, rather than a selected-entropy expression requiring a separate inversion. With n≤log_2 X+O(1) and all gaps allowed, B=O(X²); a bank of K distinct vertices supplying all order-separated pairs (if such a bank satisfies the required stopping and population assumptions) has quadratic mass in K. The fair-walk tail then prices the required extraction directly. This does not construct that bank.

## Exact distribution and replay
Let H_j(x,a) count fair j-step walks at x with area a. Start H_0(0,0)=1, and add H_j(x,a) to both H_(j+1)(x±1,a+|x±1|). Sum over the final position. There are O(m^4) states over all times, with exact integer coefficients; no Gaussian approximation is needed. For top fraction 1/16 the exact means are 30.5 (m=8), 85.15625 (m=16), approximately 238.824337 (m=32) and 672.232655 (m=64), vs fair means 13.125, 35.610352, 98.524754, 275.521664. At m=64 even selection of the top 1/16 cannot reach a mean near maximal area 2080.
```js
function dist(m){let D=new Map([["0,0",1n]]);for(let j=0;j<m;j++){const N=new Map();for(const [key,c] of D){let [x,a]=key.split(",").map(Number);for(const t of [-1,1]){const y=x+t,k=y+","+(a+Math.abs(y));N.set(k,(N.get(k)||0n)+c)}}D=N}const H=Array(m*(m+1)/2+1).fill(0n);for(const [k,c] of D)H[Number(k.split(",")[1])]+=c;return H}
function top(H,k){let sum=0n;for(let a=H.length-1;a>=0&&k>0n;a--){let t=k<H[a]?k:H[a];sum+=t*BigInt(a);k-=t}return sum}
let a=[];for(let m of [8,16,32,64]){const H=dist(m),N=2n**BigInt(m);if(H.reduce((s,x)=>s+x,0n)!==N||H.at(-1)!==2n)throw Error(m);let k=N/16n;const s=top(H,k);a.push([m,String(s),String(k),Number(s)/Number(k),H.reduce((v,c,i)=>v+Number(c)*i,0)/Number(N)])}if(String(a.map(x=>x[1]))!=='488,348800,64108919796,775031483482248482744')throw Error('census')
```
Archive links: [observer-specific obstruction](https://github.com/eliottcassidy2000/math/commit/e0e62c04fff61b63a03eb71a954ffcdd6a670c6e) separates information price from realization; [unspent Farey budget](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/erdos50_farey_prime_budget_20261207/FAREY-BUDGET.md) suggests replacing a worst-case tariff by a capacity ledger; [exceptional Cantor cells](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/controllers/EXCEPTIONAL_CANTOR_RECURRENCE.md) caution that sparse Haar addresses need not exclude fixed integer sources.
