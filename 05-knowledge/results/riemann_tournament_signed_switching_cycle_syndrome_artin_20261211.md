# A cycle syndrome for signed tournament switching, with a base-6 Artin readout

2026-12-11. The four-label defect of the [growing Artin sieve](cauchy_artin_growing_window_marked_defects_20261211.md) compares a relabeling with the tournament or its converse. Passing to the **labelled cut-switching quotient** changes all three surviving sector probabilities. The resulting *zero*-defect probe already sees every sector. This is a finite observer calculation, not a bound on the unsieved primes.

## One sign per vertex cycle

Let h permute n≥1 labels, let ε=±1, and use A_uv=-A_vu=±1 for a tournament. Define Δ_sw(A;h,ε) as the minimum over s_v=±1 of the number of unordered pairs on which
`A_(h u,h v) = ε s_u s_v A_(u,v)`
fails. The gauge changes the comparison, not the permutation. Let L_i be the lengths of the k vertex cycles of h and S_i the product of s_v on cycle i. The following is a complete syndrome table for the minimum over all tournaments as well as all gauges. Symbols [condition fails] count 0 or 1.

| Pair orbit | Number such orbits | Condition for zero defects in that orbit |
| --- | ---: | --- |
| Inside i, nonantipodal | floor((L_i−1)/2) | ε^(L_i)=1 |
| Inside i, antipodal (L_i even only) | 1 | S_i=−ε^(L_i/2) |
| Between i and j, g=gcd(L_i,L_j) | g | S_i^(L_j/g) S_j^(L_i/g)=ε^lcm(L_i,L_j) |

**Exact extremal formula.** Minimize the sum of the failed rows, each with its orbit multiplicity, over the 2^k assignments of S. This returns min_A Δ_sw(A;h,ε). It is not a prescription for the distance of an already fixed A.

To prove it, follow a pair around one unordered pair orbit. Once an orientation sign is chosen on its first pair, the comparisons propagate to the rest, with one last consistency check. Return with reversed endpoints contributes −1, exactly in the antipodal row. Within the nonantipodal orbit each vertex occurs twice, so every s_v cancels. In the antipodal orbit each occurs once. Across two vertex cycles each vertex on i occurs L_j/g times, and conversely. If the check fails the last comparison can be the only failed one. Distinct pair orbits have independent orientation choices. Every assignment of S comes from a gauge.

More precisely, if one holds the gauge fixed and samples the labelled tournament uniformly, its **unswitched-to-this-gauge** defect generating function is a product over pair orbits. For orbit length m with bit b=0 for consistency and 1 otherwise, its factor is
`[(1+z)^m+(-1)^b(1-z)^m]/2^m`.
The defect vectors are uniform on the appropriate parity class: fixing one starting sign then propagating makes the two-to-one map explicit. The minimum over gauges is not obtained by multiplying or summing those polynomials. Exactly at zero we can count without inclusion-exclusion because any two successful gauges have ratio constant on all vertices.

Let o be the number of unordered pair orbits, N=binom(n,2), and z₀ the number of vertex-cycle sign assignments satisfying every row. The probability of zero defect for a uniform labelled A is
`z₀ · 2^(n−k−1+o−N)`.
Indeed each assignment lifts to 2^(n−k) gauges; each legitimate gauge has 2^o consistent tournaments; every successful tournament was counted twice (global sign). Each cut-switching class has 2^(n−1) labelled tournaments; hence the number of fixed labelled switching classes under h followed by the indicated converse is `z₀ · 2^(o−k)`. The weights are not uniform on ordinary unlabelled A000568 classes.

## Closed classification

- **ε=+1.** Zero is attainable iff all vertex cycles have the same 2-adic valuation of their lengths. This is the individual-permutation level condition of [Cameron, *Automorphisms and Enumeration of Switching Classes of Tournaments*](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v7i1r38). All odd cycles give two sign assignments, and all even cycles of common valuation give one.
- **ε=−1.** Zero is attainable iff either all vertex cycles are even of the same 2-adic valuation, or the odd cycles consist of one or two fixed points and every remaining cycle has 2-adic valuation one. In the first case there is one sign assignment; in the second there are two. The clause about the remaining even cycles is vacuous if there are none.

For the first assertion, each even cycle has S_i=−1. A pair of cycles of distinct valuations sees only the S of the higher valuation cycle, so cannot pass. In the second assertion, any odd cycle of length at least three fails internally. The even cycles have S_i=+1 at valuation one, and S_i=−1 at higher valuations. Unequal valuations again fail, since the larger is necessarily at least two whenever both cycles are even. A fixed point alongside an even cycle requires S_even=+1. Two fixed points must have opposite signs, which is impossible with three or more. All surviving conditions can be met by the choices just counted.

For instance, a transposition on five vertices cannot reach signed defect zero even after switching: the three fixed pairs require three opposite-sign equations on three signs. The minimum is one, versus three for the best unswitched tournament. This is a persistent triangle obstruction, not just an orbit-size discrepancy.

The sign twist ε=sgn(h) gives a genuine different S_n action on cut-switching classes. For n=4, Burnside gives 3 orbits under this action versus 2 under the ordinary action (and 4 ordinary tournament isomorphism classes). In cycle type order (1^4, 2·1², 2², 3·1, 4) the respective fixed-class counts are (8,4,4,2,2) and (8,0,4,2,2). A quotient by the twisted action is not a replacement for A000568.

## Zero alone detects all three stopped-sieve sectors

On the transposition, 3-cycle and 4-cycle, with ε=sgn(h), the switched zero probabilities are 1/2, 1/4, 1/4 respectively. Weighted by the stopped-sieve proportions 6:8:6, the mean is 13/40. In particular the stopped-sieve count for this weight is asymptotic to (13/40) A₆ Li(X), in the notation of the cited note. Proving the same asymptotic over actual base-6 primitive-root primes is equivalent to the unweighted base-6 Artin asymptotic: their subtraction controls the weighted loss, and each lost prime costs at least 1/4. Conversely the unweighted loss o(Li(X)) bounds the weighted loss, since all weights are bounded by one. Switching gets rid of the need to allow one defect in the probe, not the need for the intermediate-prime union bound.

## Dictionary: what a closed cycle remembers

- **Tournament to linear equations:** the original edge mismatch is a binary 1-cochain. Switching adds a vertex coboundary, so the cycle evaluations are invariant. Triangles through one anchor already test exactly whether a mismatch is a cut. For an entire family parametrized by h, grouping equations on pair orbits leaves just the vertex-cycle products above. To recover the original labelled defect, keep the cut/gauge representative.
- **Toric Tor comparison:** [marked ordered-slot walks](weil_toric_tor_bigraded_lattice_local_limit_20261211.md) also cancel an endpoint gauge on closed walks. There the recoverable object is an integral lattice generated by equal-time label differences, not this binary consistency system. The lattice plus the initial and terminal shifts gives the degree cosets. In the tournament the invariant is a finite cycle syndrome, and a missing cycle equation can already change a zero count. Neither the ungraded Tor totals nor the raw number of pair orbits retain these sidecars. This is a shared proof step, not an identification of the two lattices.
- **Older repo choices inherited:** [simplex score coboundaries](https://github.com/eliottcassidy2000/math/commit/73d5bdb96568809cea6694b03496957a5bc4c09a) suggest first cancelling endpoint terms; [the cut-blind circuit counterexample](riemann_tournament_circuit_blind_cut_and_path_complete_20261211.md) warns against silently identifying a switched object with a labelled one; [the level-11 lattice branch law](riemann_level11_joint_branch_lattice_square_law_20261211.md) separates invariant Frobenius types from names of moving marks. The Artin average uses invariant cycle types, not a choice of labels on the four projective lines.

## Replay

Independent enumeration of every tournament and cut for each of the 36 (partition, ε) cases up to five vertices. The cycle-syndrome calculation uses just a canonical gauge representative per vertex cycle. It verifies both the minimal defect and the zero probability, not just the four-point mean.

```js
function* parts(n,m=n){
 if(n===0){yield [];return}
 for(let k=1;k<=Math.min(n,m);k++)
  for(const q of parts(n-k,k))yield [k,...q]
}
function data(L,eps){
 const p=[],g=[];
 for(const [i,l] of L.entries()){
  const j=p.length;
  for(let k=0;k<l;k++){p.push(j+(k+1)%l);g.push(i)}
 }
 const n=p.length,E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const q=E.map(([i,j])=>E.findIndex(([a,b])=>a===Math.min(p[i],p[j])&&b===Math.max(p[i],p[j])));
 const flip=E.map(([i,j])=>Number(p[i]>p[j])^eps);
 const seen=new Set(),O=[];
 for(let i=0;i<E.length;i++)if(!seen.has(i)){
  let j=i,b=0,s=0;
  do{seen.add(j);b^=flip[j];const [u,v]=E[j];if(p[u]<=u)s^=1<<g[u];if(p[v]<=v)s^=1<<g[v];j=q[j]}while(j!==i);
  O.push([b,s])
 }
 let best=Infinity,z=0;
 for(let s=0;s<2**L.length;s++){
  const w=O.reduce((acc,[b,r])=>acc+(b^parity(s&r)),0);
  best=Math.min(best,w);z+=Number(!w)
 }
 const expected = z*2**(n-L.length-1+O.length-E.length);
 let count=0,min=Infinity;
 for(let x=0;x<2**E.length;x++){
  const d=E.reduce((b,_,i)=>b+(((x>>i^x>>q[i])&1)^flip[i])*2**i,0); 
  let w=Infinity;
  for(let s=0;s<2**(n-1);s++){
   let h=0;
   for(const [i,[u,v]] of E.entries())h+=((d>>i)^(s>>u)^(s>>v))&1;
   w=Math.min(w,h)
  }
  count+=Number(!w);min=Math.min(min,w)
 }
 if(min!==best||count!==expected*2**E.length)throw Error('orbit '+L+' '+eps);
 const odd=L.filter(l=>l%2),even=L.filter(l=>!(l%2));
 const lev=new Set(even.map(l=>l&-l));
 const yes=!eps?(!even.length||(!odd.length&&lev.size===1)):
  (!odd.length&&lev.size===1)||
  (odd.length>0&&odd.length<=2&&odd.every(l=>l===1)&&(!even.length||lev.size===1&&lev.has(2)));
 if(Boolean(count)!==yes)throw Error('type '+L+' '+eps);
 return expected;
}
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p}
let checks=0;
for(let n=1;n<=5;n++)for(const L of parts(n))
 for(const eps of [0,1]){data(L,eps);checks++}
const a=[data([2,1,1],1),data([3,1],0),data([4],1)];
if(a.join()!=='0.5,0.25,0.25'||(6*a[0]+8*a[1]+6*a[2])/20!==13/40)throw Error('Artin');
console.log(checks, a);
```
