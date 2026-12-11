# The Paley observer collision ceiling is parabolic, with a mod-four split

**Proved.** For a doubly regular tournament of order p with one anchored attachment bit, every bank of fixed first-moment sign observers has a pair of attachments differing in two unanchored coordinates whose collision fraction is at least
    (6/(5√5)−o(1))/√p.
Thus correction of a fraction 1/2−ε requires ε≥(3/(5√5)−o(1))/√p, with explicit leading constant 0.268328…. This is a ceiling for first moments, not for the full spectral readouts. It applies to all orders of [doubly regular tournaments](https://arxiv.org/abs/1905.08568), including prime and prime-power Paley tournaments. Compare [Fermat's norm-based scale obstruction](fermat_tournament_observers_critical_half_error_gap_20261211.md); the quadratic profile below replaces range truncation and also penalizes biased observers.

## Exact finite inequality for each observer

Let A have entries ±1 off diagonal and A^T=−A, with A1=0 and AA^T=pI−11^T. An observer w∈{±1}^p has coefficient vector b=A^T w. Write q=p−1 for the unanchored coordinate count and u_i=[w_i=−1], ν=Σ_i u_i. The spectral identity and integral parity give
    Σ_i b_i² = p²−(p−2ν)²,     b_i/2 ≡ ν−u_i (mod 2).
The second identity uses b=−2A^T u and that all off-diagonal signs are odd. Thus, even though all entries are even, the two observer sign classes inhabit disjoint residue classes modulo four. Let a be the fraction of unanchored b_i congruent to 0 mod 4; the other fraction is 1−a. Put
    V = (Σ_unanchored b_i²)/(pq) + 4/(3p),    c=3/(5√5).
The fraction of unanchored unordered pairs i,j with b_i=b_j is at least
    [ q · (4/√p) · c · (a^(5/3)+(1−a)^(5/3))^(3/2) / √V − 1 ] / (q−1).    (1)
This is a single-observer inequality; it does not assume independent observers or randomized signs.

To see it, put mass (multiplicity)/q at each x=b_i/√p separately in its two residue classes. Smear each atom uniformly on the centered interval of length h=4/√p. Within one residue class these intervals are disjoint except endpoints. The resulting densities f_0,f_1 have total masses a,1−a, and combined second moment exactly V, since one centered cell contributes h²/12=4/(3p). If n_x are the unsmeared multiplicities, then Σ n_x²=q²h(∫f_0²+∫f_1²). Subtracting the diagonal pairs and dividing by q(q−1) gives the left side of (1).

Among all nonnegative densities on R of mass m and prescribed second moment v, the minimum of ∫f² is c m^(5/2)/√v. The minimizer is g(x)=(3m/(4R))(1−x²/R²)_+ at R=√(5v/m). For an elementary check, ∫f g is at least the integral against the untruncated quadratic because f≥0, and that integral is ∫g² by the two moments; then ∫(f−g)²≥0. Zero masses are omitted. Now minimize the sum of the two costs using v_0+v_1=V. The minimizing moment split is v_j proportional to m_j^(5/3), giving exactly the multiplier in (1). This also specifies the relaxed extremal profiles explicitly; no existence of physical observers attaining them is asserted.

## From a row bound to a physical-code bound

The residue factor in (1) is at least 1/2 (the two classes are balanced at the minimum). The energy bound gives V≤1+O(1/p). Consequently each observer has at least (2c−o(1))/√p colliding unanchored pairs. Average over the bank to find one pair i,j with at least that collision fraction. Its direction e_i−e_j is legal: choose the two attachments to have opposite signs at these two coordinates, and with all their other signs, including the anchor, identical.

For m_bank observers, unique correction of t=floor((1/2−ε)m_bank) errors requires distance at least 2t+1, leaving collision fraction at most 2ε+1/m_bank. The harmless 1/m_bank is o(1/√p) for an injective bank: each observer has O(p²) scalar outputs and the anchored input has 2^(p−1) values, so m_bank is Ω(p/log p). This proves the claimed constant. Moreover (1) bounds any bank using the average of its individual observer costs: if |Σ w_i|/p stays nonzero, the energy falls by its square while the unequal residue masses separately raise the obstruction.

## Exact two-bit benchmark for fair signs

For two unanchored coordinates i≠j, the coefficient vector A(e_i±e_j) has two unit-magnitude endpoints. For the − sign it has m=(p−1)/2 other nonzero coefficients, all of magnitude 2; for the + sign this count is m=(p−3)/2, by the off-diagonal inner product −1. Under an independent fair-sign observer,
    Pr[collision on e_i±e_j] = (1/2)·2^(−m)·binomial(m,floor(m/2)).
If m is even the two endpoint signs must cancel; if m is odd they must jointly undo the ±2 total of the other signs. Both expressions are (1/√π+o(1))/√p. This leaves the second-moment lower constant 0.536656… within about five percent of the fair-sign two-bit benchmark 0.564190…. The benchmark is only for two-bit directions: a one-bit direction under fair signs has the larger leading constant √(2/π), and these computations give no optimal upper constant over all directions or distributions.

Replay: exact parity and energy on 2,504 observers, the bound on all corresponding histograms, and exact fair-sign collision counts for every signed unanchored pair in orders 3, 7 and 11 (122 directions).

<details><summary>Node.js replay</summary>

```js
const assert=require("node:assert/strict");
const mat=p=>{const qr=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));return Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i===j?0:qr.has((j-i+p)%p)?1:-1));};
function bin(n,k){let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a;}
let observers=0, exactPairs=0,seed=8937;
function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
for(const p of [3,7,11,19,23,31,43,59,67,127,251]){
 const A=mat(p),q=p-1,J=p<=11?2**p:40;
 const counts=new Map();
 for(let r=0;r<J;r++){
  const w=Array.from({length:p},(_,i)=>p<=11?((r>>i)&1?-1:1):(rng()>>>24)<((r*79)%256)?-1:1);
  const neg=w.filter(a=>a<0).length, sum=p-2*neg;
  const b=Array.from({length:p},(_,i)=>A.reduce((s,row,j)=>s+row[i]*w[j],0));
  assert.equal(b.reduce((s,x)=>s+x,0),0);
  assert.equal(b.reduce((s,x)=>s+x*x,0),p*p-sum*sum);
  for(let i=0;i<p;i++)assert.equal(((b[i]/2-neg+ +(w[i]<0))%2+2)%2,0);
  let a=0;const bins=new Map();
  for(const x of b.slice(1)){if(x%4===0)a++;bins.set(x,(bins.get(x)||0)+1);}
  const mu=b.slice(1).reduce((s,x)=>s+x*x,0)/(p*q)+4/(3*p);
  const alpha=a/q, c=3/(5*Math.sqrt(5)), h=4/Math.sqrt(p);
  const sq=Array.from(bins.values()).reduce((s,x)=>s+x*x,0);
  assert.ok(sq+1e-8>=q*q*h*c*(alpha**(5/3)+(1-alpha)**(5/3))**1.5/Math.sqrt(mu));
  if(p<=11)for(let i=1;i<p;i++)for(let j=i+1;j<p;j++)for(const s of [-1,1]){
   const key=[i,j,s].join(",");counts.set(key,(counts.get(key)||0)+ +(b[i]+s*b[j]===0));
  }
  observers++;
 }
 if(p<=11)for(const [key,observed] of counts){const s=+key.split(",")[2],m=s===1?(p-3)/2:(p-1)/2;
 assert.equal(observed,2**(p-m-1)*bin(m,Math.floor(m/2)));exactPairs++;}
}
console.log({observers,exactPairs});
```
</details>
