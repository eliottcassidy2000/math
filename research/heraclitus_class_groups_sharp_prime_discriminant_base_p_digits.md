# The #1111 different bound with marked traces and the exact base-p digit budget

**Source ledger.** Public reading main observed at 54edabc31e96d4ed6d71259e9faca41a4c075704; [#1111](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/b2247853609fc56c0da1999ba564c0527ae32a4c) annotates the class-groups discriminant proof. In coded Project 11, [M79783 lines 19–122](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M79783.lean#L19-L122), w643227 gives the trace-as-rank identity for an idempotent and w924749 uses the degree gate d<p^k. [Lines 139–218](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M79783.lean#L139-L218) then apply that gate with k=d after CRT singles out one prime ideal, and [w776094 and w419242](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M79783.lean#L220-L271) take norms to obtain the support-only discriminant bound |Disc(K)| divides m^(d²). This pass checked the declaration and call chain, not a new Lean proof or absolute-shtuka descent.

## The right probe reads ramification, not the residue degree

Fix a completion L/Q_p with ramification index e, residue degree f, and integral ring B. The unweighted marked idempotent has trace ef. This can vanish modulo p merely because p divides f, even for an unramified factor. In the maximal unramified subextension U select y∈O_U of trace one. Such a y exists: finite-field trace is a nonzero linear functional (separability), and a lift of an element with trace 1 modulo p has unit integral trace, which can be scaled to 1. Then Tr_(L/Q_p)(y)=e. In the product of completions, project onto the marked factor and multiply by y there; the other factors receive zero, so the trace is e modulo p^k. CRT identifies this calculation with finite reductions of the original ring of integers. On the whole unramified subring the image of the weighted trace is exactly e Z_p, so no weight from that subring improves its first nonzero digit.

With local different exponent δ, the trace dual is B^∨=π^(−δ)B. If δ≥e(1+v_p(e)), then p^(−1−v_p(e))B⊂B^∨. In particular every integral trace is divisible by p^(1+v_p(e)), contradicting the marked trace just constructed. Thus
```
δ ≤ e−1 + e v_p(e).
```
This is the classical local bound (compare [Serre, Local Fields, III, different and discriminant](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Serre-Local.pdf#page=65)); here it is recovered by modifying precisely the source's marked trace step. For example the unramified cubic at 3 defined by X³−X−1 has trace of 1 equal to 3 but trace of the square of its generator equal to 2.

## Exact degree-only prime exponent and its equality shape

Write d=Σ_a d_a p^a in base p with 0≤d_a<p. Among all number fields of degree d, the sharp maximum at this prime is
```
max v_p(Disc(K)) = d + Σ_a a d_a p^a − #{a : d_a ≠ 0}.
```
Indeed local norm adds f_i δ_i. Replace a completion with parameters (e_i,f_i) by f_i copies of the part e_i in a partition of d. A part e pays at most g(e)=e(1+v_p(e))−1. Process valuations in increasing order. If the parts at level a total t p^a, write t=p q+r, r<p. Replace them by the nonzero parts q p^(a+1), r p^a. If q>0, the promoted mass gains at least p^(a+1) in the valuation-weighted sum and the number of parts can increase by at most one. If q=0, merging costs no valuation weight and strictly improves unless there was a single part. Therefore every nontrivial move strictly increases the objective. The unique optimizing partition is one part d_a p^a for each nonzero digit. Equality of the arithmetic bound requires residue degrees all one (duplicating a part of one valuation would contradict uniqueness), these precise ramification degrees, and locally maximal δ in each factor.

For sharpness, prescribe at p the product of totally ramified fields of degrees e=d_a p^a given by X^e−p (degree one means Q_p). The derivative at a uniformizer has valuation e−1+e v_p(e), so each attains the required exponent. These factors have different degrees and disjoint root sets. A monic degree-d integer polynomial sufficiently close p-adically to their product realizes the same local types by Hensel and Krasner; closeness can be imposed simultaneously with Eisenstein at an auxiliary rational prime by CRT. Explicitly, Hensel in each prescribed local field gives a root as close to the chosen one as needed, and Krasner forces its field to be that same completion. This makes the global polynomial irreducible and realizes equality at p, with no assertion that all its other ramification is constrained. The same argument realizes this optimum simultaneously at any *finite prescribed set of primes*, choosing the auxiliary Eisenstein prime outside it.

Thus on the source's support hypothesis one can replace the single d² budget by the product of these exact primewise exponents for p|m. The construction shows sharp local exponents over all degree-d fields, not within every fixed globally ramification-restricted family.

## Integral trace-pairing data

For a marked completion write δ=e·a+b, 0≤b<e. The trace pairing B→Hom_(Z_p)(B,Z_p) has cokernel B^∨/B≅B/π^δ B. Its Smith list on the ef coordinates is p^a repeated f(e−b), and p^(a+1) repeated fb (allowing unit factors). For example p^k filters have length f min(ek,δ), obtained from B/(π^δ,p^k). At the extremal digit partition the local factors are totally ramified and δ=e a+e−1 at level a, so there is one p^a factor and e−1 factors p^(a+1) per nonzero digit. This is a finite local lattice comparison. An unmarked direct sum can forget which factors belonged to which completion; no global Frobenius gluing is implied.

## Replay

Two independent partition recurrences check the formula through degree 320 at eleven primes, including uniqueness of the extremal multiset. These are tests of the arithmetic optimization, not fresh Lean kernel or class group certification.

```js
const primes=[2,3,5,7,11,13,17,19,23,29,31];
function v(n,p){let a=0;while(n%p===0){n/=p;a++;}return a;}
function cost(e,p){return e*(v(e,p)+1)-1;}
function digits(d,p){let E=[],a=1;for(;d;d=Math.floor(d/p),a*=p)if(d%p)E.push(a*(d%p));return E;}
for(const p of primes){
 let M=[0],C=[1];
 for(let d=1;d<=320;d++){M[d]=Math.max(...Array.from({length:d},(_,i)=>cost(i+1,p)+M[d-i-1]));}
 // Independent unbounded knapsack, advancing by allowed part sizes; track unique maximizing multisets.
 let B=Array(321).fill(-Infinity),N=Array(321).fill(0);B[0]=0;N[0]=1;
 for(let e=1;e<=320;e++)for(let d=e;d<=320;d++){
  const x=cost(e,p)+B[d-e];if(x>B[d]){B[d]=x;N[d]=N[d-e];}else if(x===B[d])N[d]+=N[d-e];
 }
 for(let d=1;d<=320;d++){
  const V=digits(d,p),want=V.reduce((a,e)=>a+cost(e,p),0);
  if(M[d]!==want||B[d]!==want||N[d]!==1)throw Error([p,d,want,M[d],N[d]]);
 }
}
console.log(["tested",primes.length*320,[6,7,8,31,57].map(d=>[d,...[2,3,5].map(p=>digits(d,p).reduce((a,e)=>a+cost(e,p),0))])]);
```

[Source ledger](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3577b04851e22cc445e373aa9ed6b640756f2306/sources/class-groups-discriminant-marked-trace-sharp-base-p-digit-budget.md).
