# Riesel and obstinate numbers: what the marked phases retain

Cross-read the [classical wheel in the archive](https://github.com/eliottcassidy2000/math/blob/5e7ae3969bae87f0764c22160d6fd3b0f387a547/01-canon/theorems/THM-5254-zsigmondy-wheels-covering-periods-for-k-2-n-plus-minus-1-reduce-to-the-odd-part-least-periods-24-80-112-the-classical-covering-sets-are-full-wheels-and-the-riesel-primes-meet-24-only-through-von-staudt-clausen.md), the [Riesel-to-ordinal-sum descent model](https://github.com/eliottcassidy2000/math/blob/5e7ae3969bae87f0764c22160d6fd3b0f387a547/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md), the [divergent finite-group tower manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/e932089df4b9e812a079f489e3b72d45b6f02b06/Divergence.pdf#page=13), and the [elliptic symmetric-power preprint](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf#page=2). The two manuscripts were read from their pinned PDFs, not independently proved or Lean-checked here.

## An exact obstinate progression from the marked Riesel wheel

Let k=509203 and M=5,592,405=3·5·7·13·17·241, the classical period-24 carrier. If the marked guard p divides k·2^n−1, then inverting k in the same residue ring gives p | (k^(−1)−2^n). This **preserves the exponent phase and the guard**, unlike merely reflecting n. The inverse of k modulo M is 4,688,422. Its positive odd lifts in one arithmetic progression are
```
A = 10,280,827 + 11,184,810 j,     j≥0.
```
For every n≥1, |A−2^n| is composite. The phase proof gives a divisor, not yet compositeness: the exact period-24 check below rules out 0, ±1 and ±p for every witnessed guard p. This treats both positive and negative differences and is stronger than only excluding representations A=2^n+prime. The n=0 difference is even and >2. This explicit progression is therefore obstinate in the [ordinary sense](https://oeis.org/A133122), while the separate absolute-difference conclusion is stronger. It does not assert that A+2^n is always composite: at j=0, A+2^20=11,329,403 is prime by trial division. Nor does this prove minimality in the Riesel problem.

## A divergent tower can preserve an insufficient phase read forever

The tower manuscript proves an `Aut`-iteration with strictly growing orders from a finite group, not a nontrivial repeating cycle. Its Lemma 2 and Section 9 isolate the four affine factors K=product of AGL1(p) and the common variable center calculation; Section 9 allows **any four distinct odd primes**. Choose 3,5,7,13 from the classical wheel. In each corresponding affine factor mark dilation by 2 about zero. As an automorphism of the original dihedral factor it squares the rotation and fixes the indicated reflection; its period is ord_p(2). After the first iterate the four affine groups sit as the factor K, with conjugation carrying K to its identified next copy. Their marked positions therefore continue to have periods (2,4,3,12) while the groups grow without bound.

The marked four-factor exponent read has period 12. Phases 3 and 15 give identical readings there, but in the full wheel phase 3 has guard 241 alone and phase 15 has guard 17 alone. No rule based on that four-factor reading can return a valid full-wheel guard at both phases, even if the read is kept through all finite stages. The exact phase loss is a statement about **this marked observation**, not about all observable elements of the tower. Among the 15 four-prime subsets of the classical six labels, exactly four miss only two phases (the best possible for these particular marked residues); the replay counts all of them. Compare the archive's [tagged transporter](https://github.com/eliottcassidy2000/math/blob/5e7ae3969bae87f0764c22160d6fd3b0f387a547/research/automorphism-tower-tagged-carry-exact-transporter.md), where forgetting the selected coordinates likewise loses an exact obstruction, but the canonical transition there is a different group construction.

## Symmetric powers: the phase transfer works only with an offset

Section 1.1 of the symmetric-power manuscript gives good-prime eigenvalues α,β, with αβ=p. The trace in degree m is S_m=∑_(j=0)^m α^(m−j)β^j. This is **not** the paper's power trace α^j+β^j at a prime power (Section 1.1 and Corollary 1.4). Its proof sketch in Section 1.2 uses synthetic evaluations over an arithmetic lattice category and compares local intersection estimates with a global height bound to seek cancellation between primes. Nothing in the finite phase calculation below verifies that global estimate or the announced RH conclusion.

Reduce the integral recurrence for S_m at any auxiliary prime ℓ≠p. In a finite extension of the residue field, if α≠β then S_m=0 iff ord(α/β) divides m+1. If α=β, it vanishes iff ℓ divides m+1, since α is a unit. Thus **no finite collection of unshifted unit-determinant trace probes covers all degrees m≥1**: take m a positive multiple of the lcm of their periods; then each corresponding m+1 is 1 modulo its period. Here “unit-determinant” means invertible determinant modulo the probe, not determinant equal to one. The condition matters: if one instead reduces at p and a_p≡0 mod p, the recurrence vanishes for all positive m.

The Riesel phase r is nevertheless obtained in the elementary split toy matrix diag(2,1) at the guard prime: S_m=2^(m+1)−1, so mark m+1≡n−r mod ord_p(2). The adjustable offset r is exactly what a fixed unshifted trace observation lacks. This is a finite phase dictionary, not a claim that those toy matrices are the manuscript's elliptic Frobenius operators, nor an inference from local covers to a bound on weighted sums of Frobenius traces.

## Exact replay of the classical arithmetic and marked labels

```js
const P=[3,5,7,13,17,241],K=509203,M=P.reduce((a,b)=>a*b,1),A=10280827;
const mod=(x,p)=>(x%p+p)%p;
const ord=p=>{let x=2%p,n=1;while(x!==1){x=2*x%p;n++;}return n;};
if(mod(A*K,M)!==1||M!==5592405||P.map(ord).join()!=="2,4,3,12,8,24")throw Error("phase");
let x=1,V=[];
for(let r=0;r<24;r++){
 const g=P.filter(p=>mod(K*x-1,p)===0);
 if(!g.length||g.some(p=>[0,1,-1,p,-p].some(e=>mod(A-x-e,M)===0)))throw Error(r);
 V.push(g);x=2*x%M;
}
if(x!==1||V[3].join()!=="241"||V[15].join()!=="17")throw Error("marked obstruction");
let histogram={};
for(let u=0;u<6;u++)for(let v=u+1;v<6;v++){
 const S=P.filter((_,i)=>i!==u&&i!==v),n=V.filter(g=>!g.some(p=>S.includes(p))).length;
 histogram[n]=(histogram[n]??0)+1;
}
if(histogram[2]!==4||Object.keys(histogram)[0]!=="2")throw Error(histogram);
const isPrime=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;};
if(A+2**20!==11329403||!isPrime(11329403))throw Error("plus counterexample");
```
