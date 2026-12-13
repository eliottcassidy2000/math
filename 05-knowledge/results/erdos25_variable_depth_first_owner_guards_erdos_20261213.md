# Erdős #25: variable-depth congruence guards for first-owner exposure

**PROVED, sufficient criterion and sharp finite separation.** The unrestricted logarithmic-density question remains open. Start from [the original problem](https://conjectures.io/problems/erdos25-erdos-25) and the [fixed-period hybrid guard](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/erdos25_hybrid_prime_sieve_exposure_erdos_20261211.md). A branch should stop when its own short read suffices; exactness on another branch need not increase its period. This is the transferable point from the [adaptive Ferrers refresh](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_ferrers_adaptive_affine_refresh_constant_budget_20261210.md), not a transfer of a Ferrers estimate.

## 1. A leaf needs only its own first address

At modulus m normalize the excluded residue 0≤a_m<m. The quotient k in n=a_m+mk is positive for an activated hit. At each integer hit choose the first rule in the order of increasing modulus, or in the order of activation thresholds T_m≥m if using general delays; break ties in a fixed order. Every earlier rule in that order is active when the current rule is active. Define its quotient owner guard to be any finite union of congruence leaves containing all k permitted by earlier rules, for example the leaves of an adaptive CRT tree. Represent each leaf as k≡r_i mod q_i, 1≤r_i≤q_i. The leaves can have different periods; disjointness is convenient but not required for an upper bound.

Write
```
w_m = Σ_i 1/q_i
s_m = Σ_i 1/r_i .
```
For one leaf with k=r_i+q_i b, charge b=0 at most 1/(m r_i) and b≥1 at most 1/(m q_i b). Thus by X the harmonic mass of owners of this rule is at most (s_m+w_m H_X)/m, where H_X is the harmonic sum through floor(X). It follows that
```
Σ_m w_m/m < ∞,      Σ_{m≤X} s_m/m = o(log X)
```
suffice for logarithmic density equal to the unactivated Haar mass (of the union, and of its complement respectively). Indeed truncate at a fixed finite prefix of rules: divide the tail bound by H_X, then use summability and send the prefix to infinity. Each activated prefix differs finitely from an exact periodic union. With disjoint exact leaves, Σ_m w_m/m is automatically the Haar mass of the whole union, since it sums the disjoint unactivated first-owner sets in the same order. Only the startup condition remains.

There is also a counting version: a leaf contributes at most X/(m q_i) plus one if its first address lies below X. When the latter occurs, 1/X≤1/(m r_i). Thus Σ_m (s_m+w_m)/m<∞ suffices for natural density equal to Haar. The conclusions also hold if a leaf carries additional conditional prime or pairwise-coprime block sieves: apply the fixed-period estimate to its own progression, and sum those separate bounds. No common period for different leaves is needed.

## 2. A sharp first-address separation with realizable quotient rows

Take primes 3≤d<p and consider the positive quotient set S with
```
S = { k : k≡0 mod d } ∪ ⋃(r=1,…,d−1) { k : k≡d(p−1)+r mod dp } .
```
Its exact Haar width is 1/d+(d−1)/(dp). Branch first on k mod d. The zero branch stops at period d with first address d; other branches retain exactly one leaf each at period dp. The total first-address cost is
```
s_adapt = 1/d + Σ(r=1,…,d−1) 1/(d(p−1)+r) < 1/d+1/(p−1).
```
This is optimal among exact leaf covers. The leaf covering k=d costs at least 1/d since its first positive address is at most d. Each displayed rare point is in a different nonzero class modulo d. If d does not divide a period, the leaf visits every d-class. If p also does not divide the period, it visits all p-residues independently in each d-class. If p divides the period, the leaf has one fixed p-residue, but the d−1≥2 rare p-residues are all distinct because p>d. Either way such a leaf cannot be contained in S. If d divides a period but p does not, a leaf meeting a nonzero d-class visits all p-residues of that class. Thus each rare point in an exact cover requires its own leaf of period a multiple of dp. Their first addresses cannot be later than the displayed points, proving optimality.

In contrast, **every single-period superset** of S either has full width 1 or has period a multiple of dp. If d does not divide the period, the multiples of d project to all its residues. If d divides it but p does not, each rare progression projects onto a whole nonzero d-class, again filling the projection. At any period that is a multiple of dp, all first addresses d,2d,…,pd must be listed, giving startup at least H_p/d even before the rare leaves. For p large enough that H_p≥d, even the best flat periodic superset costs at least 1, whereas the exact adaptive guard can cost arbitrarily close to 1/d. The small cost is not achieved by ignoring the rare branches.

These are actual finite first-owner quotient rows. For every excluded k-residue b mod dp take its own fresh prime q_b>dp, with at least two such primes, and set m=∏_b q_b. On the row m use a_m=0. For each forbidden b insert the earlier modulus dp·q_b with residue mb modulo that modulus; it is physically smaller than m. Since gcd(m,dp·q_b)=q_b, the restriction on n=mk is exactly k≡b mod dp. All physical moduli are distinct. At n≥m the earlier rules are already active, so precisely S remains in the row. This finite separation is not an infinite counterexample, nor an assertion that independent per-leaf sieve tests are always best.

**Remaining obligation.** Construct suitably cheap exact or enlarged adaptive guards for the arbitrary interacting quotient bans. There is no reason yet that the weighted startup sum is o(log X) for every board.

## Finite replay of flat projections and rare leaves (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a
let checked=0
for(const [d,p] of [[3,5],[3,17],[5,11],[7,19]]){
 const P=d*p, spec=Array.from({length:d-1},(_,i)=>d*(p-1)+1+i)
 const S=k=>k%d===0||spec.includes(k%P)
 for(let q=1;q<=2*P;q++){
  const T=q*P/gcd(q,P), all=new Set
  for(let k=1;k<=T;k++)if(S(k))all.add(k%q)
  if(q%P?all.size!==q:all.size!==q/d+q/P*(d-1))throw Error('projection')
  for(const k of spec)if(q%P){
   let hasOutside=false
   for(let x=k%q;x<T;x+=q)if(!S(x))hasOutside=true
   if(!hasOutside)throw Error('short exact rare leaf')
  }
  checked++
 }
}
console.log({checked})
```
