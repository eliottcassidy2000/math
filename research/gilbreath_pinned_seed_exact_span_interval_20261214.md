# A marked height-five starter can impose a maximum span, not just a minimum

Exact finite lift theorem and consecutive-prime examples. Use the [two-pass least-span lift](https://github.com/eliottcassidy2000/math/blob/57635fd9b7626c372806f002b4cf22308c334a40/research/heraclitus_gilbreath_bridge_least_span_residue_lift_20261214.md), [marked birth motifs](https://github.com/eliottcassidy2000/abstract-structures/blob/2b174b8384e9febcc308e4a28b3ed1fd4d97b2e0/abstract-concepts/gilbreath-height-five-marked-birth-and-divisibility-run.md), and [rightmost candidate strip](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md). These results turn a proposed bridge into signed comparisons between adjacent half-gaps, all first differences 1 mod 3, and an exact birth motif (4,5,1), (6,5,1), (5,1,2), or a reversal. Here the integers in the motif are pins, not residue classes. The pinned lift is necessary for a bridge, not sufficient for zero tolls on the true prime triangle.

## Exact span interval

Let M be divisible by 3. Keep the half-gap residues a_i mod M (visible from prime labels mod 2M). Orient neighboring coordinates u→v from required lower to required higher; the sign is determined by demanding |g_(i+1)−g_i|≡1 mod 3. If the residues are equal mod 3, the bridge is impossible. An arrow imposes g_v≥g_u+δ, where δ is the least positive representative of a_v−a_u mod M. The arrows of the oriented path form a DAG.

Give every vertex the least positive representative of a_i as its initial lower bound and +∞ as its initial upper bound. Put lower and upper equal to the given integer at each pin; reject incongruent pins. Propagate lower bounds forward across u→v by adding δ and taking the maximum. Propagate upper bounds backward by subtracting δ and taking the minimum. Finite bounds at each vertex remain in its residue class. Call the resulting vectors L and U.

- If some L_i>U_i there is no lift. Otherwise L is the componentwise least lift.
- If all U_i are finite, U is the componentwise greatest lift. If some U_i is infinite, a path of outgoing arrows leads to an unpinned sink of infinite upper bound, so the span can grow without bound.
- The possible half-spans are exactly the integers congruent to sum(L) mod M between sum(L) and sum(U), inclusive, with no upper constraint if sum(U)=∞. Indeed, given two ordered feasible lifts x≤y, choose a vertex where x<y latest in topological order. All its outgoing neighbors already agree with y. Increasing this coordinate by M preserves all bounds and inequalities. Iterating reaches y one M-step at a time. For an infinite upper bound, instead increase one unpinned sink.

In particular, the maximum is finite exactly when every sink is pinned. The maximum, missed by the unmarked lift, is a new upper bound on the separation of the two outer primes. These are abstract increasing odd-position tapes, not assertions of primality or consecutiveness of any artificial lift.

## Genuine strict examples

The consecutive primes (277,281,283,293,307) have true half-gaps (2,1,5,7), half-span 15. At M=6 (prime labels mod 12), the complete unpinned comparison lift passes even with the measured span: (2,1,11,1) is one witness. The only residue-compatible birth is the initial (2,1,5). This pins the two sinks and forces the fourth gap to be 1, so the maximum and minimum half-span both become 9. The marked lift fails because the measured interval is **too long**. One more residue bit is not required for this veto.

For prime labels mod 24 (M=12), the consecutive primes (2969,2971,2999,3001,3011) have measured half-span 21 and an unpinned lift (1,14,1,5). The only residue-compatible birth pins the last three positions as (2,1,5). With those two pinned peaks the only lift is (1,2,1,5), of half-span 9.

Replay through 250,000, starting at 5, checks all visible windows of 3–21 gaps with an unpinned lift of the measured span and at least one residue-compatible starter. For prime labels mod 12, marking the starter excludes 6,422 of 25,080 such windows. For prime labels mod 24, it excludes 599 of 3,753. These are local window counts, **not** new anchored wall exclusions. The unresolved step is to control the infinitely many possible anchored strip locations or prove their full toll cost. Small enumeration also checked the interval construction over 2,376 modulus-six residue/pin choices on paths of length 2–4, using each coordinate's first three positive lifts.

```js

const mod=(x,m)=>(x%m+m)%m;
const motifs=[[4,5,1],[6,5,1],[5,1,2]].flatMap(t=>[t,[...t].reverse()]);
function profile(a,M,pins={}){
 const n=a.length,L=a.map(x=>x||M),U=a.map(()=>Infinity),idx=a.map((_,i)=>i),E=a.map(()=>[]),ind=a.map(()=>0);
 for(const [i,h] of Object.entries(pins)){if(mod(h,M)!==a[i])return null;L[i]=U[i]=h;}
 for(let i=0;i+1<n;i++){const b=mod(a[i+1]-a[i],3);if(!b)return null;const [j,k]=b===1?[i,i+1]:[i+1,i];E[j].push([k,mod(a[k]-a[j],M)||M]);ind[k]++;}
 const Q=idx.filter(j=>!ind[j]);for(let i=0;i<Q.length;i++){let j=Q[i];for(const [k,w] of E[j]){L[k]=Math.max(L[k],L[j]+w);if(!--ind[k])Q.push(k);}}
 for(let i=Q.length-1;i>=0;i--){let j=Q[i];for(const [k,w] of E[j])U[j]=Math.min(U[j],U[k]-w);}
 if(idx.some(i=>L[i]>U[i]))return null;
 return [L.reduce((a,b)=>a+b),U.reduce((a,b)=>a+b),L,U];
}
function find(P,M){
 const g=P.slice(1).map((p,i)=>(p-P[i])/2);
 const witness={up:null,low:null,no:null}; let nw=0,fit=0,considered=0;
 for(let i=0;i<g.length;i++)for(let z=3;z<=21&&i+z<=g.length;z++){
  let w=g.slice(i,i+z),S=w.reduce((a,b)=>a+b),a=w.map(x=>mod(x,M)),un=profile(a,M);if(!un)break;if(S<un[0])continue;
  let all=[],pinned=[];
  for(let j=0;j+2<z;j++)for(let t of motifs)if(t.every((v,k)=>v%M===a[j+k])){all.push([j,t]);pinned.push(profile(a,M,Object.fromEntries(t.map((v,k)=>[j+k,v]))));}
  if(!all.length)continue;considered++;
  if(pinned.some(x=>x&&x[0]<=S&&S<=x[1])){fit++;continue;}
  nw++;
  const ex={prime:P.slice(i,i+z+1),w,S,un,all,pinned};
  if(!witness.up&&pinned.some(x=>x&&x[1]<S))witness.up=ex;
  if(!witness.low&&pinned.some(x=>x&&x[0]>S))witness.low=ex;
  if(!witness.no&&pinned.every(x=>!x))witness.no=ex;
 }
 return {M,considered,nw,fit,witness};
}
function sieve(N){const c=new Uint8Array(N+1),P=[];for(let q=2;q<=N;q++)if(!c[q]){if(q>3)P.push(q);for(let m=q*q;m<=N;m+=q)c[m]=1;}return P;}

console.log([6,12].map(M=>find(sieve(250000),M)));
```
