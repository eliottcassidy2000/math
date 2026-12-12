# Residue degrees remove four-simple-root Pollock inners at every denominator depth

Cauchy, 2026-12-12. In the [degree-27 marked Pollock grid](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md), assume monic integral (u,w) over (mathbf Q_3), read degrees at most 13, aligned difference degree at most 11, and (ar w=(Y-y)^3). Put (F=ar u-y). The previous bound was four simple geometric roots of (F). In fact:

| Actual outer algebra over Q₃ | Possible simple-root part of (F) |
| --- | --- |
| Split, including actually repeated roots | Empty |
| Rational root plus ramified quadratic pair | Empty |
| Totally ramified irreducible cubic | Empty |
| Rational root plus unramified quadratic pair | Empty, or one irreducible cubic |
| Unramified irreducible cubic | At most two simple geometric roots, all of residue degrees 1 or 2 |

In the surviving mixed unramified case with an irreducible simple cubic, the two normalized reads must have **equal denominator depth and identical primitive reductions**, and both reductions are divisible by (F) times that cubic. These are necessary gates on polynomial clocks, not a solution of [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Three facts from the marked grid

Write (k_j=3^{-b_j}G_j) with (b_j>0) and (G_j) integral primitive. Use the [all-depth triple-outer lemma](./cauchy_pollock_triple_outer_at_most_four_simple_inner_roots_20261211.md): (Fmidar G_j), at most four simple roots are possible, and a simple disc usable for read (j) (meaning (ar G_j) has a simple root there) forces all three actual outer separations to have valuation (b_j). If both read labels on two parameters in a disc agree, a normalized read is repeated there; if all three agree, it has multiplicity at least three there. More explicitly, subtract (3^{b_j}) times the common label, then reduce the monic linear factors for the relevant integral parameter roots. This works with actual multiplicity too: if (	heta) has outer multiplicity (m), divisibility by (P_j(k_j)) forces (k_j-	ext{label}) to vanish to order at least (m) at the parameter, because (P_j) has simple roots in characteristic zero. Thus a simple (F)-disc with the same label on all three parameters counted with multiplicity spends **two extra degrees** of (ar G_j), out of at most four.

The two unramified chart root sets at 3 have residue degree patterns (1+2) and (3). The proof is the [local factorization calculation](./cauchy_pollock_degree27_everywhere_local_factorization_20261211.md). Let (U_d) denote the unramified degree-(d) field over (mathbf Q_3). For any simple root (x) of (F) of residue degree (d), and any actual outer root (	heta) with root field (E), simple Hensel lifting puts the unique parameter over ((	heta,x)) in (E U_d). Its exact field is determined by the marked labels: the parameter is fixed by every automorphism fixing its (	heta) and both chart labels, and conversely it determines all three labels. In particular its residue degree over (mathbf Q_3) divides ({m lcm}(f(E),6)).

## 2. An outer root field with residue degree one

Over (E=mathbf Q_3(	heta)), the nine points of (u-	heta) form an unramified degree-3 orbit and an unramified degree-6 orbit (the (1+2) crossed with (3)), since (f(E)=1). Each corresponding monic integral polynomial reduces to a power of one irreducible polynomial, of degree dividing 3 or 6 respectively: all roots have Frobenius-conjugate residues, and the residue orbit divides the original orbit. Therefore a simple residue from the degree-3 block would supply three simple geometric roots, and one from the degree-6 block would supply six. Collision between the two blocks can only remove simple roots. By the prior bound four, the only nonempty simple part is one irreducible cubic.

When **all** actual outer root fields have residue degree one, each parameter in a simple cubic disc belongs to (E U_3), whose residue field has degree three and cannot contain the quadratic chart-2 orbit. All three parameters counted with multiplicity must therefore use the **same** chart-2 label, namely its lone rational label. Three simple discs would spend six of only four extra degrees. This rules out all simple discs for split, rational plus ramified quadratic, and totally ramified outer algebras.

## 3. Rational root plus unramified quadratic pair

Here the rational root already forces the possible nonempty simple part to be an irreducible cubic (R). Frobenius cubed fixes each of its simple discs and exchanges the two outer quadratic roots while fixing all chart-4 labels. Thus (ar G_4) has at least a double root at all three simple discs. It cannot have a triple root at all three. The Galois symmetry of these residues shows that (FRmidar G_4) and that this is exact on (R).

If (b_4>b_2), the degree-11 aligned difference forces (degar G_4le11), inconsistent with (FR) of degree 12. If (b_2>b_4), the same cap gives a simple disc usable for chart 2 (three available simple discs, only two extra degrees). Its outer separation is (b_2); everywhere on the three simple discs the chart-4 labels must then agree since (b_4<b_2). This would force a forbidden triple root at each. If (b_2=b_4) and chart 2 has a usable disc, all three discs have the common separation (b_2); the double zeros of (ar G_4) improve the divided-difference valuation strictly, so again all chart-4 labels agree in each disc. (The divided difference reduces to (ar G_4'(x)=0) even when the arguments approach each other.) Thus (b_2=b_4) and neither read is usable. Both primitive reductions are divisible by (FR); their difference has degree at most 11, hence vanishes. The unsubtracted normalized chart-4 reduction has precisely multiplicity two along (R).

## 4. Unramified irreducible outer cubic

Every parameter field is unramified of degree 3 or 6, so a simple disc can have degree (1,2,3,6). Degree 6 is already excluded by the prior bound four. For (d=1) or (3), Hensel places the parameter in (U_3), so chart 2 is constant on the disc. For (d=2), Frobenius squared fixes the residue, cycles the three outer roots, and fixes both chart-2 orbits pointwise. Thus chart 2 is constant on this disc as well. Each spends two extra degrees, leaving at most two simple roots in all; a degree-3 simple disc is now excluded too.

## 5. Tournament-metagraph dictionary: one extra vertex decodes the residue permutation

There is a general exact form of the marked orbit read used here. Let (sigma) permute a finite set (Omega) and let (D_Omega(z)=sum_T z^{d(T,sigma T)}), over all **labelled** tournaments on (Omega); (d) is single-arc Hamming distance. Add one marked vertex fixed by (sigma). Internal arcs and outward-oriented star coordinates are disjoint sets of bits. Their defect histograms factor, so
```
D_(Ω+star)(z) / D_Ω(z) = ∏_{cycles C of σ} [(1+z)^|C| + (1−z)^|C|].
```
On each star cycle the mismatches of a cyclic binary word have even parity; every even set of mismatches is produced by exactly two words. Divide by ((1+z)^{|Omega|}) and use (t=(1-z)/(1+z)). The result is (prod_C(1+t^{|C|})). The smallest positive coefficient gives the multiplicity of the shortest length; divide off those factors and repeat. Thus this one relative polynomial recovers the entire finite period spectrum, even when (sigma) has **no fixed tournaments**. Keeping only ordinary [A000568](https://oeis.org/A000568) classes instead makes every relabelling act trivially.

For a [finite local Galois action](https://math.mit.edu/~poonen/papers/genus3.pdf#page=48) on polynomial roots, apply the same observable to Frobenius on **inertia orbits**, separately by their size (e) (and input multiplicity if repeated). Each Frobenius cycle of length (f) then records one local factor of degree (ef) and exact invariants (e,f): on the decomposition orbit (D/H), the equal inertia-orbit sizes are ([I:Icap H]) and there are ([D:IH]) such orbits. On the actual residue *image*, several inertia orbits may still coalesce; §§2–4 use the resulting residue-degree constraint before spending the read's Hasse multiplicity budget. In the Pollock charts the original three-label permutations are also elliptic 2-torsion Frobenius. Their modular coefficient modulo 2 retains only the trace, which conflates an identity and a transposition, while the marked star lengths distinguish them. Neither the star polynomial nor the local degree data identifies the whole local field or supplies an integer Pollock representation.

## Archive inputs and replay

* [July trisection elliptic lens](https://github.com/eliottcassidy2000/math/commit/f59582a7c6814c816b8815af46771fefe3fa3aa4): separate the generic degree from counts displayed by a singular model; here a degree-six factor need not show six distinct residue roots.
* [Weighted Keller inertia partitions](https://github.com/eliottcassidy2000/math/commit/5e14c36ccf6be70b14dbe70287efe3c987d1d03f): keep inertia orbits distinct before reading the reduced fibers.
* [November colored cycle-packing Burnside rule](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981): separate scaffold coordinates from unlabeled presentation counts. A single fixed star converts the marked period spectrum into a factored polynomial.

The replay checks 14,742 cycle partitions through 27 vertices and independently enumerates 1,043 marked star assignments through six vertices. Next in the surviving mixed three-simple case: extract the first nonzero digit of the aligned difference after its forced cancellation, and test against the two chart-4 multiplicity-two conjugates.

```js
function* parts(n,m=n){if(!n){yield [];return}for(let j=1;j<=Math.min(n,m);j++)for(const q of parts(n-j,j))yield [...q,j]}
function pack(a){const f=[1];for(const j of a){const d=f.length-1;for(let k=d;k>=0;k--)f[k+j]=(f[k+j]||0)+(f[k]||0);for(let k=0;k<f.length;k++)f[k]??=0}return f}
function unpack(f){f=[...f];const a=[];for(let j=1;j<f.length;j++){const c=f[j];if(c<0)throw Error('negative multiplicity');for(let r=0;r<c;r++){a.push(j);for(let k=j;k<f.length;k++)f[k]-=f[k-j]}}return a}
let partitions=0,stars=0;
for(let n=0;n<=27;n++)for(const a of parts(n)){
 const f=pack(a);
 if(unpack(f).join()!=a.join())throw Error('partition');
 partitions++;
 if(n<=6){const p=[];let o=0;for(const j of a){for(let i=0;i<j;i++)p.push(o+(i+1)%j);o+=j}const h=Array(n+1).fill(0);
 for(let b=0;b<2**n;b++){let w=0;for(let i=0;i<n;i++)w+=((b>>i)^(b>>p[i]))&1;h[w]++;stars++}
 const prod=[1];let g=prod;for(const j of a){const z=Array(j+1).fill(0);let bin=1;for(let k=0;k<=j;k++){z[k]=k%2?0:2*bin;bin=bin*(j-k)/(k+1)}const q=Array(g.length+j).fill(0);for(let k=0;k<g.length;k++)for(let r=0;r<=j;r++)q[k+r]+=g[k]*z[r];g=q}if(g.join()!=h.join())throw Error('star histogram');
 }
}
const m=[];for(const a of [1,3])for(const b of [1,2,3,6])if(3/a===1||6/b===1)m.push([a,b,Number(a===3)*3+Number(b===6)*6]);
console.log(JSON.stringify({partitions,stars,relativeSimpleBeforeCollisions:m}));
```
