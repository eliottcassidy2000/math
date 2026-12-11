# Erdős #25: crossing core exhaustion with signed private overlap

**PROVED, restricted natural-density theorem.** A cheap divisor cut can remove arbitrarily complicated crossing core tails. On the finite remaining core chart, the private test can be made with the *signed* residue discrepancy on each common divisor. This combines the earlier [carrier cut](erdos25_coordinate_carrier_cut_erdos_20261210.md) and [private overlap bound](erdos25_laminar_private_gcd_energy_erdos_20261211.md); neither the carrier count nor the raw gcd second moment is new. Full [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## Criterion

Use congruences \(a_i\bmod m_i\) with finite activation times \(T_i\ge m_i\) and \(m_i=d_iq_i\), where every \(q_i\) is coprime to every \(d_j\); the \(q_i\) need not be mutually coprime. Denote the core cylinder at row \(i\) by \(C_i=a_i\bmod d_i\).

For every \(\epsilon>0\), suppose we can keep a subfamily with **finitely many distinct core cylinders** so that every omitted row has a designated carrier \(b_j\bmod e_j\) with \(e_j\mid d_i\) and \(a_i\equiv b_j\bmod e_j\). The list of distinct carriers can be infinite but must have \(\sum_j1/e_j\le\epsilon\). For each such cut let \(L\) be the lcm of the retained core moduli (or 1 if empty). In a cell \(u\bmod L\), pool the retained private labels into sets \(F_q\subseteq\mathbb Z/q\) of distinct residues.

For each cell require that either \(\sum_q |F_q|/q<\infty\), or the private union has full Haar measure. In the divergent case this latter assertion follows from the following signed test. For \(g=(q,r)\), set
\[
h_{q,g}(t)=\#\{b\in F_q:b=t\bmod g\}-|F_q|/g.
\]
For increasing finite prefixes put \(R=\sum_q |F_q|/q\). It suffices that along some subsequence with \(R\to\infty\),
\[
 \sum_{q\ne r}\frac{(q,r)}{qr}
       \sum_{t\bmod(q,r)}h_{q,(q,r)}(t)h_{r,(q,r)}(t)=o(R^2).
 \tag{1}
\]
A condition that does not depend on cut selection or phase balance is the earlier sufficient bound
\[
  \sum_{q\ne r}\frac{((q,r)-1)B_q B_r}{qr}<\infty,
\]
where no private modulus \(q\) has more than \(B_q\) possible distinct marks in the whole family. This latter version applies to every subfamily, without checking (1) on its new cells.

Then the activated union has natural density equal to its full unactivated profinite Haar measure. More strongly, it is approximable in upper natural density by finite original rule lists. This gives the joint density for any finite list of translated hit/survival tests by finite-prefix approximation and the union bound on the approximation errors.

## Proof

For two distinct private moduli the joint Haar probability is \(g/(qr)\) per pair whose residues agree modulo \(g\), and zero for any other pair. Subtracting \(|F_q||F_r|/(qr)\) gives exactly the summand of (1). Thus the variance of the total private hit count is at most \(R\) plus (1)'s left side. Chebyshev gives probability of no private hit tending to zero along the subsequence. Alternatively, maximize the number of compatible pairs to recover the unsigned bound.

Now fix a cut and a cell \(u\bmod L\). For each token \((q,b)\), all matching retained rows have the same joint progression in that cell. Choose one witness rule for each token kept in a finite approximation. If \(R_\infty\) is finite, the tail token \((q,b)\) gives at most \(\lfloor X/q\rfloor\) hits up to \(X\) even if its rows use different clocks: every such hit lies in \(b\bmod q\) and is at least \(q\). Hence the total normalized missed count in this cell is at most the tail token mass. Tokens already represented by one witness may produce misses below its activation time, a finite initial error for a finite list. If the private union is Haar-full, take finite witness lists whose periodic union fills as much of the cell as desired. Its eventual actual count is the same as its periodic count to leading order, because finitely many finite delays affect only finitely many integers. All extra hits in the cell must lie in its small complement. There are finitely many cells, so these approximations can be combined.

For omitted rows the carrier period divides the arriving modulus. A hit in \(b_j\bmod e_j\) lies at or above \(e_j\) and costs at most \(X/e_j\) counts across **all** rows assigned to that carrier. This uniform estimate, not counting in the possibly huge intersection period of crossing core cylinders, costs at most \(\epsilon X\). The omitted Haar mass is at most \(\epsilon\) as well. Sending the finite-prefix error and \(\epsilon\) to zero proves the result.

## Two separations

**Signed balance can beat divergent overlap.** Take a fixed prime \(\ell\), tags \(q=\ell p\) with distinct other primes, and one residue per tag. Partition the \(p\)'s into \(\ell\) classes by cycling through the currently least-weighted class as each new \(1/p\) weight arrives, and give the tag the corresponding residue modulo \(\ell\). The class reciprocal weights differ from their mean by a bounded amount at every stage: adding to a least-loaded class keeps the range at most the largest weight seen. In this example the exact variance is \(O_\ell(R+1)\), since the covariance sum including diagonals of the *shared-residue* discrepancy equals \(\ell^{-1}\sum_t(W_t-W/\ell)^2\), where \(W_t=\sum_{p\text{ in class }t}1/p\) and \(W=\sum_tW_t\); removing those diagonal terms can only lower it. Meanwhile the unsigned off-diagonal sum is \((\ell-1)R^2+O_\ell(1)\). This example is sanity for the signed test, not a new density result for the moduli \(\ell p\).

**Shielded dense axes with unbounded private rank.** Reserve 2 and 3, and choose infinitely many distinct additional core primes \(s_{j,a}\), \(1\le a\le j\), with finite reciprocal sum so the remaining primes still have divergent reciprocal sum. For each \(j,a\) put \(d=2^j3^j s_{j,a}\); require residue zero modulo \(2^j s_{j,a}\), but allow every one of the \(3^j\) residues modulo \(3^j\). The coordinate-label cost at 3 is infinite. Nonetheless the tail \(j\ge J\) uses only the carriers \(0\bmod 2^j\) of total cost \(2^{1-J}\). At any \(j\) the zero-mark cores form a crossing clique of size \(j\), so no fixed finite number of laminar lanes covers these designated core cylinders.

Use the [unbounded-rank prime-pool bank](erdos25_laminar_private_gcd_energy_erdos_20261211.md) on the reserved private side. Partition its whole finite blocks into countably many disjoint infinite subbanks and give each listed core cylinder its own subbank. Every physical modulus is distinct even when the core modulus is the same for many phases, since the tags are distinct globally. Each core gets divergent private reciprocal weight with summable total unsigned overlap; arbitrary private phases and arbitrary finite delays work. No deletion of finite total reciprocal weight can erase a whole core. Nor does a bounded-residual-rank sparse repertoire cover these moduli after such a deletion: restrict to any one fixed core modulus \(d\), and project a proposed divisor repertoire to its private-prime parts. Since discarded core parts divide \(d\), the projected reciprocal log moment is at most \(d\) times the given moment, and the residual private rank is still bounded. This contradicts the prime-pool separation on that core's infinite subbank (the same block proof applies). All hits are even, and the positive-width full union equals the union of the core cylinders up to Haar null sets.

## Scope and replay

The summable carrier hypothesis is not derived from small Haar tail width alone. A residue of an intersection can land before its lcm; the CRT variance controls private coverage and does not prove the existence of a legal divisor that can be charged at that landing. The finite test checks the cut and cell counts, including the earlier 16/27 endpoint control.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a*b/gcd(a,b);
const C=(n,m,a)=>n%m===a;
const full=(n,[d,a,q,b])=>C(n,d,a)&&C(n,q,b);
const row=(n,r)=>n>=r[4]&&full(n,r);
const gates=[[8,0],[16,8],[27,11],[25,17]];
const R=[[6,5,7,2,52],[15,4,7,2,105],[10,9,11,3,120],
 [40,8,7,1,310],[48,8,7,6,336],[54,11,11,7,595],[75,42,7,1,550]];
let tail=0,charts=0,points=0;
for(let k=0;k<=gates.length;k++){
 const keep=R.slice(0,3+k), G=gates.slice(k);
 for(let i=3+k;i<R.length;i++){
  const [d,a]=R[i], [e,c]=gates[i-3];
  if(d%e!==0||a%e!==c)throw Error("certificate");
 }
 const D=G.reduce((s,[e])=>lcm(s,e),1);
 const W=G.reduce((s,[e])=>s+D/e,0);
 let extra=0;
 for(let X=1;X<=3500;X++){
  if(R.some(r=>row(X,r))&&!keep.some(r=>row(X,r)))extra++;
  if(D*extra>X*W)throw Error("tail");
  tail++;
 }
 const L=keep.reduce((s,[d])=>lcm(s,d),1), P=lcm(L,77);
 for(let u=0;u<L;u+=Math.max(1,Math.floor(L/63))){
  const F=new Map();
  for(const [d,a,q,b] of keep)if(C(u,d,a)){
   if(!F.has(q))F.set(q,new Set());
   F.get(q).add(b);
  }
  let literal=0;
  for(let n=u;n<P;n+=L){literal+=Number(keep.some(r=>full(n,r)));points++;}
  let N=1,E=1;
  for(const [q,f] of F){N*=q;E*=q-f.size;}
  if(literal*N!==(P/L)*(N-E))throw Error("chart");
  charts++;
 }
}
if(!(C(200,16,8)&&C(200,27,11)&&lcm(16,27)>200))throw Error("late intersection");
console.log({tail,charts,points});
```

Output: `tail=17500, charts=358, points=27566`.
