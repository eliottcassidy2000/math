# An invisible Gilbreath switch can carry an arbitrary CNF formula

2026-12-12. Start with the [short guarded switch](https://github.com/eliottcassidy2000/math/commit/14436ff94fb9f679fca0208ef968173ebfef1ba2): half-gaps (2,1,3,2) and (2,3,1,2) have identical parity and identical **first** difference row (1,2,1). Existing packings keep every selection admissible. Here the same invisible switches carry the opposite kind of information: prime-tuple admissibility can impose an arbitrary Boolean condition on their selections.

**Theorem.** Given any CNF formula F on n Boolean variables, one can construct n disjoint translated copies of that switch, a shared outside frame of fixed marked sites, and a bank of designated odd primes. Each assignment selects one variant in each copy. All 2^n selected tuples have the same number of marked sites, the same raw half-gap parity word, and the same first and all later integer difference rows. The tuple is fully prime-tuple admissible **if and only if** F is true. More strongly, exactly the designated primes for the falsified clauses fail: no other prime ever obstructs any assignment. The construction has polynomial bit complexity in the formula size. This is a theorem about residue admissibility, not about finding primes at the marked sites or controlling the join gaps.

## Local switch

In ordinary (unhalved) offsets the two configurations are

    (0,4,6,12,16)         and         (0,4,10,12,16).

Call their common union U={0,4,6,10,12,16}. The mobile mark is 6+4b for the bit b∈{0,1}. The first and last half-gaps in each copy are both 2 and the endpoints coincide, so arbitrary material outside a copy cannot change its first-row identity. The two varying half-gaps remain odd in both choices. Multiple nonoverlapping copies preserve both properties simultaneously. The union U itself misses a residue modulo 2,3,5 and has fewer than p points for all p>=7.

## One prime reads one clause

Discard repeated literals and tautological clauses first. An empty clause can be replaced by two contradictory unit clauses on the same variable (introducing one variable only if necessary). For each remaining clause C choose a distinct odd prime p_C>32(n+1). Enumerate its variables by j=1,...,t_C, and reserve the t_C missing residues h_j=32j. If b_j^* is the unique falsifying value of that literal, impose this residue for its copy's translation offset:

    s_(i_j) ≡ h_j−(6+4 b_j^*) mod p_C.

Thus the mobile mark hits h_j precisely for the falsifying value, and none of the other possible or fixed marks of that copy touches any hole. Indeed its other relative locations are distinct offsets within 16 of h_j, while holes are 32 apart and separated from both modular endpoints. Any variable absent from this clause is translated by zero modulo p_C, so its entire local union stays in [0,16] and avoids all holes.

For this same prime add one fixed frame mark in each of the p_C−t_C **non-hole** classes. At all other designated primes prescribe those frame marks to have residue zero, which is never a hole. Hence the background at p_C fills exactly the complement of its holes. The selected tuple saturates the entire residue field if and only if all its literals hit their holes, i.e. if and only if C is false. Different clause primes can program completely different translations of the same switch by CRT.

## No unintended prime checks

There are N=5n+sum_C(p_C−t_C) marked sites for every assignment. At every non-designated prime q<=N set all translations and frame marks to residue zero. The resulting residues are contained in U modulo q, so no such prime saturates. For q>N there are too few selected points to saturate, irrespective of how large the coordinates are. The designated primes are <=N whenever there is a clause, since t_C<=n. For the vacuous empty formula all choices stay admissible by the same rule.

Impose all these residues jointly by CRT. Use sufficiently separated lifts of each residue class to put the n copies in increasing disjoint intervals, then all frame marks in increasing order beyond them. The modulus is even and all imposed parity residues are zero; consequently every coordinate has the same even parity and the ordinary differences give integer half-gaps. The frame and all joins are independent of the assignment. Translating the entire result so that the first point is zero, if desired, changes no saturation test.

For polynomial complexity, one can choose the specified number of clause primes in a polynomial-size interval above 32(n+1), by standard prime counting, and find them by trial division in polynomial time in n plus the clause count. The number of frame marks and the list of tested primes are then polynomial. The CRT modulus has polynomial bit length, and disjoint placements need only successive polynomial multiples of it. Given an assignment, checking all primes up to the number of selected marks is polynomial. On this explicit representation, admissibility of some selection is therefore NP-complete, and counting admissible selections is parsimoniously as hard as counting satisfying assignments (and belongs to #P). This complexity statement is for the constructed switch-selection problem, not for testing primality or for unrestricted prime gaps.

## What the separation rules out

The same raw parity and all future integer rows can belong to one arithmetic selector that admits every bit, one that admits none, or one with any prescribed CNF. Running the difference recursion on a representative is sound for every apex in that family; substituting its one arithmetic sieve result for the other selections is not. The distinction is exactly at the retained *marked sites*, not at a later numerical height.

Archive connections:
- [Excluded absorbers and Boolean totient support ledgers](https://github.com/eliottcassidy2000/math/commit/4eb8a0f5eebe7d288535af8840ac92dea6210c88): use an otherwise saturated arithmetic ledger and let one missing ingredient per literal act as its Boolean test.
- [Residue factoring and the tournament image census for Lonely Runner](https://github.com/eliottcassidy2000/math/commit/87a99942ec222b81620ca3d1922e84723875ec5d): two observers factor through different data. Here difference rows miss the residue gates, rather than residue gates missing a covering density.
- [Odd-prime valuation coupling under a fixed Collatz prefix](https://github.com/eliottcassidy2000/math/commit/5d444008a6769d2d00c5d1416c8a516a020428c9): pin the visible dyadic trace while programming odd-prime observations. The present fixed trace includes actual integer difference rows, not merely a shared parity prefix.

The replay constructs the actual CRT integer coordinates for a three-variable formula, then checks all eight assignments against every relevant prime and compares their first difference rows and gap parity words. The 416-site tuples admit bitmasks 4, 5 and 7, with bit 0 taking the first variable.

```js
function crtReplay(){
 const U=[0,4,6,10,12,16], fixed=U.filter(x=>x!==6&&x!==10);
 // Clause entries are (variable index, unique falsifying bit).
 const C=[[[0,0],[1,1]],[[0,1],[2,0]],[[1,0],[2,0]]],Q=[131,137,139],n=3;
 const N=5*n+Q.reduce((s,p,j)=>s+p-C[j].length,0);
 const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d!==0);
 const P=Array.from({length:N-1},(_,i)=>i+2).filter(prime);
 const modulus=P.reduce((s,p)=>s*BigInt(p),1n);
 const e=Q.map(p=>{const g=modulus/BigInt(p),u=Number(g%BigInt(p));let h=1;while(u*h%p!==1)++h;return g*BigInt(h);});
 const s=Array.from({length:n},(_,i)=>{
  let v=0n;
  C.forEach((c,j)=>{const slot=c.findIndex(([k])=>k===i);if(slot>=0)v+=e[j]*BigInt(32*(slot+1)-(6+4*c[slot][1]));});
  return BigInt(2*i)*modulus+v%modulus;
 });
 const frame=[];
 for(let j=0;j<C.length;++j)for(let r=0;r<Q[j];++r){
  if(r%32===0&&r/32>=1&&r/32<=C[j].length)continue;
  frame.push(BigInt(2*(n+frame.length))*modulus+e[j]*BigInt(r)%modulus);
 }
 const abs=x=>x<0n?-x:x;
 let ref=null,parity=null;const good=[];
 for(let b=0;b<1<<n;++b){
  const points=s.flatMap((x,i)=>[...fixed,6+4*((b>>i)&1)].sort((a,z)=>a-z).map(y=>x+BigInt(y))).concat(frame);
  let row=points.slice(1).map((x,i)=>(x-points[i])/2n);
  const sig=row.map(x=>Number(x%2n)).join();
  for(let t=0;t<1;++t)row=row.slice(1).map((x,i)=>abs(x-row[i]));
  const fold=row.join();
  if(ref===null){ref=fold;parity=sig;}else if(ref!==fold||sig!==parity)throw Error("dynamical mismatch");
  const failed=P.filter(p=>new Set(points.map(x=>Number(x%BigInt(p)))).size===p);
  const target=C.flatMap((c,j)=>c.every(([i,v])=>((b>>i)&1)===v)?[Q[j]]:[]);
  if(failed.join()!==target.join())throw Error("arithmetic mismatch");
  if(!failed.length)good.push(b);
 }
 return {marks:N, good};
}
console.log(crtReplay());
```
