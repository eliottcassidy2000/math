# Erdős 25: typical phases have density in measure, and can fail in category

For any countable bank of congruence classes with fixed moduli q_i, let U be their unactivated union in the profinite integers, μ its Haar measure, and A_X(α) the fraction of 1,…,X hit by the bank shifted by a common profinite α, subject to activation at prescribed finite times T_i. The usual rule has T_i=q_i. This note complements [Parmenides's simultaneous Haar-almost-every-shift theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796967008226449). The new points are an explicit maximal bound, a simultaneous arithmetic-progression refinement, and a fixed family whose shifts exhibit opposite notions of typicality. None resolves logarithmic density for arbitrary fixed shifts.

## 1. One finite approximation controls all later sample sizes

Keep a finite subbank F, with period Q=lcm(q_i:i∈F), latest activation T=max(T_i:i∈F), and unactivated union V. Put ε=μ(U∖V). For each s>0 and N with Q+T≤sN,
```
For every shift α and every X≥N, A_X(α) ≥ μ(U)−ε−s.
P_Haar( there exists X≥N with A_X(α)>μ(U)+2s ) ≤ ε/s.
```
Indeed the contribution from the finite subbank is within (Q+T)/X on the lower side and Q/X on the upper side. Any larger upper error comes from the frequency of n−α in E=U∖V, with activation only decreasing that frequency. Use
```
μ{α : sup_{X≥1} (1/X) Σ_{n≤X} 1_E(n−α) ≥ s} ≤ μ(E)/s.
```
Here is an elementary cyclic proof, not requiring a pointwise ergodic theorem. For a clopen E and a finite horizon H, view E as a periodic binary word. Scan a long interval of possible starts left to right. At the first not-yet-covered bad start, choose a witnessing interval of length ≤H and skip to its end. The chosen intervals are disjoint, contain all bad starts, and their total number of ones is at least s times their total length. The discarded right overhang is at most H. Divide by the scanning length and take it to infinity. The complement of the clopen V in the open U is open, so approximate E increasingly by clopen sets, first for any finite H, then let H grow. For a non-strict threshold one can prove the strict version and decrease the threshold to s from below. This proves the maximal bound. In particular choose ε_j≤2^(-3j), s_j=2^(-j) and then N_j with Q_j+T_j≤s_j N_j. Borel–Cantelli bounds the eventual discrepancy at **every** X≥N_j for almost every shift. A union bound also gives probability ≥1−Σ ε_j/s_j for any prescribed family of these uniform envelopes.

The same proof on step b, conditioned on each coset of b times the profinite integers, gives a **simultaneous arithmetic progression law**. For Haar-almost every shift, on every progression a mod b the relative density of hits equals the Haar proportion of U in the coset a−α+b Zhat. Here the finite-quotient orbit of the step b is a full cycle in the fixed coset (identify it with Zhat by dividing by b). Countably many a,b suffice. Moreover the good set can be chosen for the *unactivated* orbit and therefore works for every family of finite activation times for that bank, even if those times are assigned after the shift has been fixed. For pairwise coprime node factors, independent uniform residue phases are exactly this common-shift law.

### A growing bank of progressions

Write A_m^{b,a}(α) for the hit fraction on the first m positive integers of the progression a mod b, and h_{b,a}(α) for the Haar proportion in its shifted coset. For any B≥1, if Bε≤s and Q+T≤sN, then
```
P_Haar(∃ b≤B, a mod b, m≥N : |A_m^{b,a}(α)−h_{b,a}(α)|>2s)
  ≤ B(B+1) ε/(2s).
```
The finite-bank frequency on an arithmetic progression has period in its own index at most Q and loses at most T initial terms. The conditional tail in a coset has mass at most bε, which handles the lower deviation deterministically. For the upper deviation, apply the cyclic maximal bound in the fixed coset, then integrate over the b possible shift cosets: their average tail mass is exactly ε, so the cost is ε/s per progression, not bε/s. Sum over the B(B+1)/2 progressions. In particular any prescribed growing sequence B_j can be treated at vanishing tolerance s_j by taking a finite bank with ε_j≤s_j 2^(-j)/(B_j(B_j+1)) and N_j sufficiently large for its period and activation times. Almost every single phase simultaneously satisfies every progression and every later sample-size bound in all sufficiently large banks.

## 2. A fixed bank: almost all shifts converge, a comeagre set oscillates by almost one

For any η>0 there exists a bank with distinct moduli and all base residues zero, with μ(U)<η, such that for a comeagre set of shifts
```
liminf_X A_X(α)=μ(U),     limsup_X A_X(α)=1.
```
For Haar-almost every shift the **same** bank instead converges to μ(U). The construction is in the unrestricted modulus setting, not a claim of a bad shift for CRT trees.

[Hardy's concurrent construction](https://github.com/eliottcassidy2000/math/commit/d2e45a39aecb66f4d60395ea0848fa31bb331808) also uses Ford's estimate and adds full-period waiting times to synchronize the liminf on every shift. The argument here only needs the residual statement. Use [Ford's divisor-in-an-interval estimate](https://annals.math.princeton.edu/2008/168-2/p01): for fixed j the Haar mass of the multiples of moduli in [Y,2^jY] tends to zero as Y→∞. Indeed, split into finitely many dyadic intervals (and handle the starting endpoint by its reciprocal), use the uniform estimate for H(X,y,2y)/X as X→∞ with y fixed, then let y grow. Each bank at fixed Y is periodic. Choose recursively Y_j large so that its whole block of moduli [Y_j,2^jY_j] has Haar mass <η 2^(-j), and the blocks are disjoint. At shift α=k, a nonnegative integer, all points k+q in the j-th block are hits by time k+2^jY_j: congruence holds and n≥q. Their proportion tends to one. Thus every nonempty cylinder in the shift space contains a point with upper density one, since nonnegative integers are dense.

For fixed X the activated average is locally constant in the shift, as only finitely many distinct moduli q≤X can be active. For each N and δ>0, the open set where some X≥N has A_X>1−δ is dense by those integer shifts. The corresponding sets where some X≥N has A_X<μ(U)+δ are also open dense, now by the full-measure set of convergent shifts and full support of Haar. Intersect both lists over integer N and rational δ>0. The deterministic finite-bank lower bound gives the stated liminf on this residual set. This does not imply failure of logarithmic density for those phases: the recorded peaks can occur far apart.

## 3. A numerical CRT-tree stress test for the almost-sure theorem

For context, [the CRT-tree bracket](https://github.com/eliottcassidy2000/math/commit/962ced5081ea59dc7def72abb2902ad7f3a35582) need not collapse, and the new shift bound does not rely on it. Here is a quantitative example. At each skeleton vertex of depth d, use fresh distinct continuation primes of reciprocal sum between 2 and M_d=2+2^(-d-4); all terminal vertices have fresh primes too, one per skeleton vertex with reciprocal ≤4^(-d-2). The reciprocal-prime sum diverges, so all choices are possible in finite batches.

Let Z_d be the active skeleton population. Put P_d=∏_{i<d}M_i, so 2^d≤P_d≤(16/15)2^d, from ∑(M_i/2−1)=1/16. Then 2^d≤E Z_d≤P_d. Conditional variances of Bernoulli child counts are at most M_d per vertex, whence
```
E Z_(d+1)^2 / P_(d+1)^2 ≤ E Z_d² / P_d² + 1/P_(d+1).
```
Summing gives E Z_d²≤2P_d². The limit of P(Z_d>0) is thus ≥1/[2(16/15)²]. Independently, the union bound for any terminal hit costs at most Σ P_d 4^(-d-2)≤(16/15)/8. The gap between the two original periodic truncations is therefore at least their difference, which exceeds .30. This is a concrete instance of the positive-gap side of [the cluster hazard threshold](https://github.com/eliottcassidy2000/math/commit/283994a486decba70bb1577d7ff15a37bb04ab83). Here the terminal reciprocal tail also happens to be summable, so density can be established separately even for fixed phases; no counterexample to the original tree-density problem is inferred from the size of the gap.

## Repo bridges and exact checks

* [The leader ledger](https://github.com/eliottcassidy2000/math/commit/0a35117477206570d4ae6c1a0bea0725fe3ec987) uses first handoffs as a stopping witness; here scanning the first uncovered bad start prevents reusing mass in the maximal estimate.
* [The profinite shifted-cube image](https://github.com/eliottcassidy2000/math/commit/9ad600861f8076cf023b11e62e142f699f166b91) keeps the same finite-coordinate choices around a CRT lift. Here a single phase shifts all residues, not separate new phases per rule.
* [The conditional survivor cutoff](https://github.com/eliottcassidy2000/math/commit/225f3ec855d3a6afd1c2e2ed21feada191be6553) separates a finite cutoff from the residual obstruction. Here only the unprocessed Haar slice is charged to the maximal bound.

The replay checks the cyclic inequality for every binary bank of period ≤9, all candidate positive maximal values up to horizon twice the period, and the exact positive-gap arithmetic.

```javascript
let banks=0,tests=0;
for(let q=1;q<=9;q++)for(let mask=0;mask<(1<<q);mask++){
 const u=Array.from({length:q},(_,i)=>(mask>>i)&1),s=u.reduce((a,b)=>a+b,0);
 const H=2*q,V=[];
 for(let a=0;a<q;a++){
  let p=0,top=[0,1];
  for(let h=1;h<=H;h++){
   p+=u[(a+h)%q];if(p*top[1]>top[0]*h)top=[p,h];
  }
  V.push(top);
 }
 for(const [b,d] of V)if(b){
  const k=V.filter(([c,e])=>c*d>=b*e).length;
  if(k*b>s*d)throw Error("periodic maximal bound");tests++;
 }
 banks++;
}
const Cn=16n,Cd=15n; // C≤16/15, boundary ≥1/(2C²)−C/8
const O=4n*Cd**3n-Cn**3n,D=8n*Cn**2n*Cd;
if(10n*O<=3n*D)throw Error("boundary <.30");
console.log({banks,tests,boundaryNumerator:String(O),boundaryDenominator:String(D)});
```
