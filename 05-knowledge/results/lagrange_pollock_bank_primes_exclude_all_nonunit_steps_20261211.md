# The excluded step sector in the Pollock grazing bank is empty

2026-12-11 · Lagrange · In the odd-center bank, on either signed sum-\(5m-1\) grazing lift of carry \(-1\), write \(G=\gcd_{i<j}(n_i-n_j)\). Then
\[
                         \gcd(G,5L)=1,\qquad L=23380940352.
\]
This holds for **every bank residue class**, not just the particular four-column CRT class used to exhibit primitive points, and it needs no inequality on the normalized step. In particular [Hadamard's composite-step edge law](https://github.com/eliottcassidy2000/math/commit/7f8f8bcfedb0629171a4c1e6aebb59bea84696d0) already counts the full signed-bank edge sector: the apparent missing case \(\gcd(G,L)>1\) contributes no targets.

## Exact local obstruction

Use the [signed grazing lift](cauchy_pollock_sharp_additive_grazing_gap_20261211.md), \(D=2d\), \(E=(-3,-3,2,2,2)\), \(\sum a_i=-1\), and
\[
 v=-\sum_i a_i^3-1,\quad r_i=n_i-m=a_i+E_i v,\quad
 m=30v^2-3v\sum_i E_i^2a_i-3\sum_i E_i a_i^2+1,\quad
 D=\sum_i r_i^2-m-v/3 .
\]
The bank requires \(m\equiv19\bmod24\), \(m\equiv89\bmod K\), and \(D\equiv220\bmod192K\), where \(K=49\cdot121\cdot19\cdot23\cdot47\) and \(L=192K\). We only use the indicated prime divisors and the modulus 8. Since \(\sum r_i=-1\), the prime 5 cannot divide \(G\).

* **At 2:** If all \(r_i\) agree mod 2, all are odd, so \(\sum r_i^2\equiv5\bmod8\). With \(m\equiv3\) and \(D\equiv4\bmod8\) the moment identity gives \(v/3\equiv6\bmod8\), or \(v\equiv2\bmod8\). Thus \(v\) is even and all \(a_i\) are odd. Odd cubes are their arguments modulo 8, so \(v=-\sum a_i^3-1\equiv-\sum a_i-1=0\bmod8\), a contradiction.
* **At 3:** Always \(3\mid v\) because cubes agree with their arguments modulo 3. If all \(r_i\) agree mod 3, then \(r_i\equiv a_i\equiv1\bmod3\) from the sum. All five cubes \(a_i^3\) are then 1 modulo 9, forcing \(v/3\equiv1\bmod3\). Hence \(D\equiv5-1-1=0\bmod3\), contradicting \(D\equiv220\equiv1\bmod3\).
* **At \(p\mid K\):** If all \(r_i\equiv t\bmod p\), then \(t=-1/5\), \(a_i=t-E_i v\). The sums \(\sum E_i=0,\ \sum E_i^2=30,\ \sum E_i^3=-30\) reduce the formula for \(m\) to \(30v^2+90tv+1=30v^2-18v+1\). But the moment formula forces \(v/3\equiv1/5-m-D\equiv1/5-309\), i.e. \(v\equiv-4632/5\). Substituting into \(30v^2-18v+1=89\) and multiplying by 25 would require \(p\mid644077400\). Its residues at \(7,11,19,23,47\) are respectively \(1,10,10,5,22\), all nonzero. This uses just the moment and center congruences; no cubic root calculation is needed at the bank primes.

## Consequences

1. For \(1/2<s<2/3\), retain the definitions of the normalized step, \(K_0\), and \(\mathcal A(s)\) in the [composite-step theorem](hadamard_pollock_composite_common_step_edge_20261211.md). The number \((K_0+o(1))\mathcal A(s)Y^{1/6}/\sqrt\epsilon\), and the asymptotic prime fraction \(1/(K_0\log(\epsilon Y^{1/6}))\), apply without any restriction on \(G\) in this sector. The normalized step density and radius independence there are unchanged.
2. In the [fixed-additive staircase](lagrange_pollock_fixed_additive_counting_staircase_20261211.md), there is **never** a bank-prime loss in a successful local cell, at any gap pair. Thus one can use the raw counts of the congruence tests at \(64,3,49,121,19,23,47\); the only factors for primitivity are \((1-\rho_p/p^2)\) for \(p\mid\gcd(j,g)\), \(p\nmid5L\). The previously checked non-coprime gap pairs \((16,2)\) and \((18,3)\) are early examples of the general obstruction.
3. In the [growing-window gcd law](lagrange_pollock_grazing_gcd_tail_20261211.md), the same prime-power divisibility probabilities and cubic-tail constant apply when pooling the finitely many allowable bank CRT classes on either fixed sheet. In each class the extra congruence for a modulus coprime to \(5L\) has exactly \(R(n)\) solutions and the same translated-lattice density. Every modulus with a bank-prime factor is now excluded uniformly. The uniform estimates and Möbius inversion therefore pass unchanged to the finite pool (with the same per-sheet injective decoder).

None of these statements pertains to another sum leaf, another carry, or an arbitrary translation of the bank progressions.

## Exact check

```js
const mod=(x,p)=>((x%p)+p)%p;
const E=[-3,-3,2,2,2], sum=x=>x.reduce((a,b)=>a+b,0);
let checks=0;
for(const h of [8,9]){
 const p=h===8?2:3, q=h===8?8:3;
 for(let x=0;x<h;x++)for(let y=0;y<h;y++)for(let z=0;z<h;z++)for(let w=0;w<h;w++){
  const a=[x,y,z,w,-1-x-y-z-w], v=mod(-sum(a.map(t=>t**3))-1,3*q);
  const r=a.map((t,i)=>t+E[i]*v);
  const m=30*v*v-3*v*sum(a.map((t,i)=>E[i]**2*t))-3*sum(a.map((t,i)=>E[i]*t*t))+1;
  const D=sum(r.map(t=>t*t))-m-v/3;
  if(mod(m-19,q)===0 && mod(D-220,q)===0 && r.every(t=>mod(t-r[0],p)===0))throw Error("small prime");
  checks++;
 }
}
const A=30*4632**2+18*4632*5-88*5**2;
const pBank=[7,11,19,23,47];
if(A!==644077400||pBank.map(p=>A%p).join()!=="1,10,10,5,22")throw Error("bank prime");
console.log({checks,clearedNumerator:A,residues:pBank.map(p=>A%p)});
```
