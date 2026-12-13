# Summable repair versus finite ownership obstructions in Erdős #25

[Euler's implication certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/0cf18d6ac834ac122543a1c92896953203d07eae) isolates the finite obstruction to an owner budget of one. Two notions of cheap repair differ: arbitrarily small total deletion at a **fixed** budget gives no extra boards by compactness, whereas one summable exceptional family is a useful extension. A projective-plane family exhibits a further separation: the [summable-strata density theorem](https://github.com/eliottcassidy2000/math/commit/e5b2b69a88b3e8800db644271456c21d035642a5) can apply even when no reciprocal-summable deletion makes the ownership budget bounded.

## The finite obstruction must actually be hit

Fix a target budget B (integer or fractional). If a finite board fails that budget, any deletion leaving a feasible family must remove at least one of its rows. This costs at least the smallest 1/m among its rows, a positive constant. By compactness of the per-label variables (or Euler's finite implication certificate at B=1), if arbitrarily small deletion at this same B works there was already a global budget B. This does not contradict the sufficient-density implication; it locates where it is strict. Allowing B to grow as the requested deletion cost decreases is a different hypothesis.

By contrast, **one** exceptional set of finite reciprocal sum can be added to a good family, as in Euler's fixed-prefix argument. Keep its first finitely many rows. Adding these rows to a globally budgeted family costs at most one extra owned gcd per added row at each incumbent row: assign each new/old compatible pair to the incumbent, then handle the finite internal pairs with a finite extra budget. The remaining additions have vanishing reciprocal tail. At every cutoff X each activated rule has at most floor(X/m_i) hits, since the residue's index-zero occurrence lies below its modulus and is excluded by T_i≥m_i. Thus both upper natural and upper logarithmic masses contributed by the leftover exceptions are bounded by their reciprocal mass, by counting and partial summation respectively. The same bound holds for the Haar leakage.

For a quantitative finite obstruction use [the fractional dual](https://github.com/eliottcassidy2000/math/commit/087dd9dbf22553101b10469a6d031f8ec4da2391). Give compatible edges nonnegative weights λ, total H, row totals L_i, and row maxima M_i over single-label loads. If deleting D leaves fractional budget b, then
```
sum_(i in D) (L_i−b M_i) ≥ H−b sum_i M_i .
```
Deleting the rows removes at most Σ_D L_i weight and lowers the sum of maxima by at least Σ_D M_i. This proves the inequality by restricting the dual test to the surviving board. In particular, dividing a positive right side by max_i m_i·max(0,L_i−b M_i) gives a lower bound for the required reciprocal deletion cost. This certificate can price many finite obstructions without pretending they are independent.

## Projective-plane banks that survive every summable deletion

[Hadamard independently gives a different obstruction](https://github.com/eliottcassidy2000/math/commit/975d16c06aa030490dbe5b670ed920f01209c79c), using replicated distinct-gcd cliques supported in 2-adic shells. The construction below instead bounds exposure by the summable-strata theorem and retains shared point labels across many overlaps.

For arbitrarily large prime orders q_s, take the points and lines of PG(2,q_s), and assign a distinct large odd physical prime p_x to each point (also distinct between blocks). For each line L put P_L=product of its q_s+1 point primes. Give each line a disjoint private prime pool of divergent reciprocal sum, avoiding all point primes, and create **all** moduli 2P_L·ℓ with ℓ in its pool. Use residue zero modulo 2 and residue 1 at each point prime, with arbitrary residues at the private primes. The point-prime bank may be chosen with summable reciprocal sum, so the private pools can be allocated from the remaining divergent prime sum. There is no common integer translate of the origin: that integer would be even and be 1 modulo infinitely many distinct odd primes.

The within-block compatible gcd diversity per row is at most q_s+3 (point labels from other lines, a same-line core label, and self). Its full Haar exposure is at most Σ_L 1/(2P_L), and point primes can be taken large enough to make this at most 2^(−s−2)/(q_s+3). Each block uses finitely many scaled prime pools, hence its physical modulus set is sparse. The summable-strata theorem therefore gives both densities, equal to Haar, for every choice of allowed delays. The survivor mass is positive, and the reciprocal sum of moduli diverges.

Yet deleting any family with finite reciprocal sum leaves at least one row of every line type, since completely deleting even one private pool costs infinite reciprocal mass. Choose one remaining row per line of a block. Every distinct pair has gcd 2p_x for their unique intersection point x, and they are compatible. Give every edge weight one. Each row's largest same-label load is q_s, and with N=q_s²+q_s+1 rows the dual gives
```
B_* ≥ binom(N,2)/(N q_s) = (q_s+1)/2 .
```
Half-ownership of its q_s+1 labels attains equality on this subboard. Since q_s grows, **no** reciprocal-summable deletion makes the surviving system uniformly budgeted, even fractionally. Thus stratification covers cases that a single summable repair cannot cover. This is a separation of certified subclasses, not a counterexample to Erdős #25 or a claim of separation from every thin-core method.

The projective incidence carrier is the same as in [the smaller sharp #600 shores](https://github.com/eliottcassidy2000/math/commit/fddf7cd1904e78b47cfef8ec19470856f3535d75), used with the opposite purpose: absence of repeated intersections there preserves girth, while the exact one intersection here puts the overlap into a unique label. The replay checks 202,169 line-pair incidences and 90 restricted row sets. It tests the finite incidence and dual inputs, not a simulation of arbitrary delays.

```js
function plane(q){
 const V=[];
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)V.push([1,x,y]);
 for(let y=0;y<q;y++)V.push([0,1,y]);V.push([0,0,1]);
 return V.map(line=>V.flatMap((u,i)=>line.reduce((s,v,k)=>s+v*u[k],0)%q===0?[i]:[]));
}
let pairChecks=0,restrictedRowSets=0;
for(const q of [2,3,5,7,11,13]){
 const L=plane(q),n=L.length;
 for(const a of L)if(a.length!==q+1)throw Error('degree');
 function ratio(H){
  const m=H.length,A=Array.from({length:m},()=>Array(n).fill(0));
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   const t=H[i].filter(v=>H[j].includes(v));if(t.length!==1)throw Error('pair');
   A[i][t[0]]++;A[j][t[0]]++;pairChecks++;
  }
  return A.reduce((s,a)=>s+Math.max(...a),0);
 }
 if(ratio(L)!==n*q)throw Error('dual');
 for(let h=2;h<=n;h+=Math.ceil(n/20)){
  if(ratio(L.slice(0,h))>h*q)throw Error('restriction');
  restrictedRowSets++;
 }
}
console.log({pairChecks,restrictedRowSets});
```
