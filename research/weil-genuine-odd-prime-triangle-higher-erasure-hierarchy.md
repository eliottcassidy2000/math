# Exact higher erasure weights for genuine odd-prime triangles

Let V=F_p^r, p odd, and N=|V|. Phases g:V→F_p satisfy g(0)=0 and are taken modulo linear maps. A physical report is g(x)+g(y)−g(x+y), with inputs unordered and all three roles distinct and nonzero. Write d_s for the smallest number of erased physical reports that hide an s-dimensional space of phases. Put L=(3N−9)/2 and B_s=sL−3 binom(s,2).

**Theorem.** For N≥21 and 1≤s≤N/18, provided
`2B_s + floor(6B_s/(N−5)) + floor(4B_s/(N−4)) < N²/6`,
we have **d_s=B_s**. The displayed hypothesis is automatic for N≥55. At equality every hidden space is spanned, modulo the linear gauge, by indicators of s named nonzero points. The sets of names that work are exactly the sum-free sets (doubling included) containing no antipodal pair. In particular N=81 gives the first four weights **117, 231, 342, 450**, rather than the full ordered weights **238, 470, 696, 916**. In the common range the ordered weight exceeds twice the genuine weight by exactly 4s.

The inputs are the [ordered vector-majority hierarchy](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md), the [puncture identities and degree](https://github.com/eliottcassidy2000/absolute-shtuka/blob/173b62d66faee45f46c4f04917169b54b56241e7/sources/split-witt-odd-prime-triangle-unordered-distinct-fault-distances.md), and the [genuine two-phase case](https://github.com/eliottcassidy2000/absolute-shtuka/blob/465f194184e56d0d0fee76a287ca916752a86460/sources/split-witt-genuine-odd-prime-triangle-second-erasure-weight.md). The bank here does not merge distinct input pairs that give proportional reports.

## One gauge after puncturing, not separate scalar repairs

Stack a basis for a hidden phase space into f:V→F_p^s. If its genuine union has D≤B_s failures, the corresponding ordered count is w=2D. Writing δ for the additivity defect, use
```
δf(x,y)+δf(x+y,x)=δf(x,x)+δf(2x,y)
δf(x,y)+δf(x+y,−x)=δf(x,−x).
```
At most five choices of y in the first identity, or four in the second, fail the prescribed genuine-role conditions when x≠0. Each map from (x,y) to a genuine ordered query on the indicated witnessing side is injective. The respective bounds on failing deleted rows are floor(3w/(N−5)) and floor(2w/(N−4)). The proofs use nonzero vectors, not ordered-field inequalities, so apply directly to the union. Zero-input rows vanish.

For completeness, let ε be the resulting full failure fraction. For any x, the two samples D_x(y)=f(x+y)−f(y) and D_x(y+z) agree with probability at least 1−2ε, by the δ-tests at (x+y,z) and (y,z). The samples are independent uniform draws when y,z are uniform, hence the modal value has mass at least 1−2ε. The difference identity for x,x',x+x' and 6ε<1 prove additivity of the modal values. Subtract the resulting linear map. Each point where the new f is nonzero contributes at least (1−2ε)N failures in its row, so the new support A has size m≤εN/(1−2ε)<N/4. Its nonzero vector labels span F_p^s: otherwise a nonzero combination of the original basis phases would have been linear.

## Count overlaps before counting cancellations

A point belongs to L genuine rows. For a pair a,b there are at most three shared rows, with exactly three iff neither is twice the other and b≠−a. Let P≥0 be the summed shortfall from three over all active pairs. Let T_live count live rows with all three roles active, and E_2 be the canceled rows with exactly two roles active. Inclusion–exclusion gives
```
D = m L − 3 binom(m,2) + P + T_live − E_2.
```
A row with exactly two active points can cancel only when their labels are proportional. There are at least s projective classes of labels. For class sizes n_i, convexity gives sum binom(n_i,2)≤binom(m−s+1,2), by placing all excess labels in one class. Hence E_2≤3 binom(m−s+1,2). With j=m−s this gives D≥B_s+j(L−3m); L−3m>0. Thus D≤B_s forces m=s. The labels are now independent, so E_2=0 and every three-active row is live. Therefore equality requires P=0 and no three-active row, exactly the stated no-doubling, no-opposites, and no-distinct-sums conditions.

Such sets exist: take the preimage under a nonzero linear functional of the residues whose integer representatives lie strictly between p/4 and p/2, and take any s of those points. This interval has at least p/6 residues for odd primes, its elements have no opposites inside, and its pair sums lie between p/2 and p without wrap. The resulting point indicators are independent modulo linear maps, as nonzero linear maps have support at least 2N/3. Finally 2B_s=3s(N−2−s)≤(17/108)N²−N/3, and the deleted-row multiplier is at most N/(N−5), proving the claimed automatic range.

## Three archive transfers

- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): a guard is a restriction on actual marked incidences. Here the guard has an extra antipodal exclusion that the ordered sum-free rule did not need.
- [Affine-line torsion gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/affine-line-torsion-gluing/README.md): taking modal values of all differences in a common vector alphabet ensures that the same repaired frame works for every linear combination.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): span yields at least s independent directions, while repeated projective directions, not repeated report addresses, are the only source of two-role cancellation.

Scope: a finite additive readout law, not arithmetic descent or a global shtuka construction.

## Incidence replay

```js
const assert=(t)=>{if(!t) throw Error("replay mismatch")};
for(const [p,r] of [[3,4],[5,3],[7,3],[11,2],[59,1]]){
 const N=p**r, L=(3*N-9)/2, A=Array.from({length:N},(_,i)=>i);
 const add=(x,y)=>{let z=0;for(let q=1;q<N;q*=p){
  z+=q*((x%p+y%p)%p);x=Math.floor(x/p);y=Math.floor(y/p);
 }return z};
 const incidence=A.map(()=>[]);
 const rows=[];
 for(let x=1;x<N;x++)for(let y=x+1;y<N;y++){
   const z=add(x,y);if(!z)continue;
   const k=rows.length;rows.push([x,y,z]);
   for(const a of rows[k])incidence[a].push(k);
 }
 for(let a=1;a<N;a++)assert(incidence[a].length===L);
 const sets=incidence.map(v=>new Set(v));
 for(let a=1;a<N;a++)for(let b=a+1;b<N;b++){
   const c=incidence[a].filter(k=>sets[b].has(k)).length;
   assert(c<=3 && (c===3)===(add(a,b)!==0 && add(a,a)!==b && add(b,b)!==a));
 }
 const safe=A.filter(a=>4*(a%p)>p && 2*(a%p)<p);
 const cert=[];
 for(let s=1;s<=Math.floor(N/18);s++){
  const q=new Set(safe.slice(0,s).flatMap(a=>incidence[a])); 
  assert(q.size===s*L-3*s*(s-1)/2);cert.push(q.size);
 }
 console.log({p,r,N,checks:N*(N-3)/2+1,first:cert.slice(0,4),last:cert.at(-1)});
}
```
