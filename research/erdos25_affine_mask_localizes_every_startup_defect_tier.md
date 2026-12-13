# Erdős #25: localizing a defect by a legal affine mask

The [startup boundary theorem](https://github.com/eliottcassidy2000/math/blob/f918db2b05a5d85ddfacab1e490e42313c3cceaa/research/hadamard_erdos25_residual_boundary_measure_20261213.md) and [canonical multiplicity tiers](https://github.com/eliottcassidy2000/math/blob/7f802ed86e68653784f9f4accb4954edbe58841b/research/erdos25_startup_residual_is_canonical_modulo_density_zero_20261213.md) give weak defect measures, potentially with nontrivial spatial distributions. We construct a valid distinct-modulus system that retains precisely the restriction of those measures to a chosen closed p-free mask, at a known dilation. This complements, rather than claims, the already documented [subfamily gliding-hump reduction](https://erdosproblems.ai/wiki/research/erdos_25/basic_reductions) and the [robust extraction from a positive defect](https://github.com/eliottcassidy2000/math/blob/64a5efaa3c5731f92530d3cebe3bb25d5aa3d99c/research/hadamard_erdos25_thinning_robust_counterexample_extraction_20261213.md).

## Statement

Let p be a prime, let G be the profinite integers, and let B be closed and depend only on the coordinates away from p. In particular B may be any clopen chart or union of charts whose periods are prime to p. It may have positive boundary mass. Let T(x)=p x+s, 0≤s<p, and let B* be the full p-coordinate cylinder over the image of B's non-p coordinates under T. Thus T(B)=B*∩(s mod p). Set D=G outside B*.

For each k≥1 separately, let E_k be integers with at least k active witnesses, and U_k the Haar event of at least k unactivated witnesses. Suppose along an ordinary or harmonic subsequence the empirical measure of E_k tends weakly to rho_k. One new system with distinct moduli and legal activations transforms, for **every fixed tier** on corresponding subsequences, the empirical and defect measures to
```
rho*_k = Haar|D + (1/p) T_*(rho_k|B),
sigma*_k = (1/p) T_*(sigma_k|B),    sigma_k = rho_k − Haar|U_k .
```
The new Haar tier itself has measure distribution `Haar|D + (1/p) T_*(Haar|(U_k∩B))`. These equations describe all cluster measures, jointly for any finite set of tiers (or along a diagonal subsequence). No residual is manufactured where none existed.

## Construction

1. Replace each original rule (modulus m, residue a, activation A) by `(p m, p a+s, p A+s)`, reducing the residue if needed. On the line n'=p n+s it is exactly the old rule. For the original #25 convention A=m, simply use the required default activation p m for the new rule: p n+s≥p m iff n≥m. This reserves the namespace of all p-divisible moduli.
2. Partition D into a countable disjoint union of clopen residue cylinders `D_j=[b_j]_(q_j)` with all q_j prime to p. This can be done by a cofinal divisibility chain of p-free periods: at each refinement use the first cylinders wholly in D which have not been covered. Choose a disjoint divergent-reciprocal pool of tag primes for every j, deleting tags r≤q_j and r=p. Add rules with modulus q_j r, residue b_j modulo q_j and zero modulo r, activated at their modulus. They stay in D. Their moduli are p-free and all different: the unique largest prime factor is the private tag r, so no accidental equality occurs even when some tags appear in other parent periods.

Inside each D_j, Haar-almost every point has infinitely many auxiliary witnesses by the independent tag tests and divergence of the reciprocal tag sum. For each fixed k, the actual set M_k of integers with ≥k auxiliary witnesses has empirical measures converging weakly to Haar|D, for both averages. For a finite set of parents and a finite set of tags in each one, periodic approximation gives the lower bound and recovers the entire Haar mass on increasing those finite sets. For the tail of parents, every activated hit in D_j is at least q_j, so there are at most 2X/q_j+0 hits through X (zero if q_j>X); the sum of 1/q_j over all parents is Haar(D). Partial summation gives harmonic control too. The proof works on every clopen test set. It does **not** assume that the bare set of integers lying in D or B* has the corresponding density.

## Why the mask transports the measure even at a positive boundary

The padded image T(E_k) has subsequential empirical limit `eta_k=(1/p)T_*(rho_k)`. For natural averaging this is direct counting; for harmonic averaging use `1/(p n+s)=1/(p n)+O(n^-2)` and the ratio of harmonic normalizers. Round cutoffs inside each length-p block: the rounding does not affect any limit. Also `eta_k≤Haar` since rho_k≤Haar and the normalized affine pushforward of Haar is Haar on the embedded coset.

Any fixed M_k can be approximated from within, up to arbitrarily small upper density, by a finite activated auxiliary subsystem satisfying the same multiplicity threshold, hence by a clopen subset of D with finitely many activation exceptions. This follows from the equality of M_k's density to Haar(D), because the smaller finite systems increase to its Haar target. It follows that the intersection of T(E_k) with M_k tends along the chosen subsequence to `eta_k|D`: use clopen tests on a finite approximation and bound the tail on the integer side by its upper density and on the limit side by domination by Haar. This step avoids using a false continuity claim for traces at a positive-mass boundary.

The new kth hit set differs from `T(E_k) ∪ M_k` only where the auxiliary multiplicity lies strictly between 0 and k; that is a subset of `M_1 outside M_k`, a set of density zero for both means. Add the limits and subtract their intersection. The same identity holds at the unactivated Haar level, since the auxiliary count there is infinite almost everywhere in D and zero off D. This proves the displayed formulas, including the defect identity. Every old subsequence transports and, conversely, compactness and the cutoff rounding allow every new limit to be obtained in this way.

## Consequences

* Distinct logarithmic defect measures with the **same total** in one system are not invisible to the class of legal #25 systems. A clopen B separates them, choose a prime p outside its period, and their new scalar masses differ by their difference on B divided by p. This exposes spatial oscillation, if one exists, without asserting any such example.
* For the [archived programmable natural spike](https://github.com/eliottcassidy2000/math/blob/db9559f80627998d27f08c4dc13f561fa4b0321c/05-knowledge/results/erdos25_programmable_natural_spikes_log_invisible_erdos_20261211.md), its full-coverage spike subsequence has defect Haar outside the original union. The mask realizes the exact affine restriction of that defect to B at the new natural spikes, and remembers the zero harmonic defect on the two specified cutoff sequences. This is a localization of an existing natural effect, not a logarithmic counterexample or a claim about all intermediate cutoffs.
* Compared with the [two-colour multiplicity observer](https://github.com/eliottcassidy2000/math/blob/e24a973acad95608c5ab428d23cb56dc320f02f1/research/ramanujan_erdos25_two_colour_escape_tomography_20261213.md), this is a spatial transformation of one actual rule system, not an expectation over retention probabilities. The open [Erdős #25](https://www.erdosproblems.com/25) issue remains the creation or exclusion of nonzero logarithmic defect.

## Finite replay

Tests the affine activation, CRT namespace and pointwise tier sandwich for 102,200 marked integers with 1,338 auxiliary rules, not the infinite limit.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,b)=>(a%b+b)%b;
const cap=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
const count=(n,L)=>L.reduce((s,[m,a,t])=>s+(n>=t&&mod(n-a,m)===0?1:0),0);
let checks=0,crtChecks=0;
for(const p of [2,3,5,7])for(let s=0;s<p;s++)for(let q=2;q<=12;q++)if(gcd(p,q)===1){
 const mask=[];let j=0;
 for(let b=0;b<q;b++)if(mod(b+s,3)!==1)for(let k=0;k<2;k++){
   while(cap[j]===p||cap[j]<=q)j++;
   const r=cap[j++],m=q*r;
   let a=0;while(a%q!==b)a+=r;
   if(a%r!==0||a%q!==b||m%p===0)throw Error("CRT namespace");
   mask.push([m,a,m]);crtChecks++;
 }
 const L=[[2,1,2],[3,2,5],[6,4,13],[7,1,7],[9,3,22]];
 const S=L.map(([m,a,t])=>[p*m,mod(p*a+s,p*m),p*t+s]);
 if(new Set([...S,...mask].map(([m])=>m)).size!==S.length+mask.length)throw Error("moduli");
 for(let N=1;N<=700;N++){
  const v=count(N,S),h=count(N,mask),actual=count(N,[...S,...mask]);
  const expected=N>=p+s&&N%p===s?count((N-s)/p,L):0;
  if(v!==expected||actual!==v+h||(h>0&&mod(N%q+s,3)===1))throw Error("transport");
  for(let k=1;k<=4;k++){
   if((v>=k||h>=k)&&actual<k || actual>=k&&v<k&&h<k&&h===0)throw Error("tier sandwich");
  }
  checks++;
 }
}
if(checks!==102200||crtChecks!==1338)throw Error([checks,crtChecks]);
```
