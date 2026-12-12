# Dirichlet GRH as unweighted triangle counts in one regular tournament tower

This is an exact translation, not a new proof of the equivalent analytic estimate. It makes the [weighted character relay](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/dirichlet_grh_tournament_character_relay_20261208/README.md) and [signed triangle-circulation translation](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/triangle-circulation.md) literal in a different sense: **ordinary unweighted triangles on fixed edges of one nested, simple, regular tournament**, without character weights, a prime-power layer, or an (X)-dependent rescaling. Only the cut between real data and the reference clock is marked.

## The dictionary

Fix q≥1 and d=φ(q). At integer x≥2 use a data item for each prime ≤x coprime to q, marked by its unit residue, and insert b(x)=floor(Li_2(x)/d) reference items, where Li_2(x)=∫₂ˣ dt/log t. Process births in time order, allowing any fixed tie order; a checkpoint uses all items born by its time. Take a fixed root marker 0, a reference marker *, and one marker a for each unit residue. In a base tournament on the markers and items set 0→*, 0→a, and let 0 beat every item. Let * beat exactly reference items and a beat exactly prime items having residue a. Set all remaining comparisons by one fixed order; data-to-data edges in particular do not depend on the item type.

Each base vertex u becomes an ordered pair u⁺,u⁻. Between pairs whose base arc is u→v orient a four-cycle u⁺→v⁺→u⁻→v⁻→u⁺. Add one apex A and the three edges A→u⁺→u⁻→A for each pair. Every vertex has outdegree one per other pair plus one in its own triangle (the apex obtains one per pair), so every checkpoint, and every intermediate full-pair prefix, is regular. The inclusion maps preserve all earlier arcs.

Let c_a(x) be the number of directed triangles through the fixed arc 0⁺→a⁺, and c_*(x) its reference analogue. In an odd regular tournament with common score m, the cyclic-triangle count on u→v is m−|N⁺(u)∩N⁺(v)|. Every data pair adds one common outneighbor precisely when the two relevant plus markers agree in their base comparisons with that item. The root marker always beats it, so the increment is one exactly at a match for the residue or reference clock, respectively. Subtracting the marker-only initial value gives the exact identity
```
[c_*(x)−c_a(x)] − [c_*(seed)−c_a(seed)] = π(x;q,a) − b(x).
```
Here seed denotes the fixed board before any data or reference pairs. Ordinary Chan–Pak Hamilton counts on the individual three-card observations give the same readout: a transitive triangle contributes one Hamilton path and a cyclic one contributes three. Summing H over the cards containing the marked arc gives N−2+2c_a in an N-vertex board. The difference of the two card sums, divided by two and centered at seed, recovers the same discrepancy. This is **not** the ordinary Hamilton count of the entire tower.

## Exact equivalence and scope

For each fixed q, square-root-with-epsilon growth of these centered differences simultaneously in a, for every ε>0, is equivalent to critical-line confinement for the primitive Dirichlet characters inducing the characters mod q (including ζ). The floor adds less than one. One may measure the estimate by vertex number N instead of x: for fixed q the ordinary prime number theorem gives N asymptotic to 2(1+1/d)x/log x, independent of GRH. No uniformity in q is asserted.

Forward, the standard twisted Chebyshev estimate under GRH (see [the primary explicit-formula application, §4](https://academic.oup.com/qjmath/article/74/4/1505/7240642)) gives the prime-count estimate by deleting higher prime powers and partial summation. Conversely multiply the prime errors by the character values and use orthogonality to center the principal character only. Partial summation with log t yields θ(x,χ)−δ_χ x=O(x^(1/2+ε)), with ε adjusted; the higher powers cost O(√x log² x). For Re s>1 the Mellin transform of ψ(x,χ)−δ_χ x, multiplied by s, equals −L'/L(s,χ)−δ_χ s/(s−1). The bound makes this holomorphic for Re s>1/2. A zero there would give a pole, and the functional equation gives the other side for primitive characters. Imprimitive Euler factors add no zeros in the open critical strip.

## What the geometry forgets

Two arbitrary input streams with the same number of inserted items give identical boards after deleting the fixed marker pairs; even without deletion they can differ in only O_q(N) arcs if the data-to-data order and apex are kept. Such streams can prescribe linear discrepancy, for example by putting all prime-type items in one residue and none in another. Thus neither exact regularity nor any unlabeled cut-limit or limiting finite tournament-density information can force the required estimate. The per-mark counts retain a signal the limiting board discards. Replacing the entire prime statement by an unmarked graph-limit statement would lose the difficulty.

### Exact replay
The replay tests 598 residue readouts at all prefixes in five small moduli, with arbitrary interspersed reference births. The finite identity does not require an analytic reference clock; the GRH specialization is the specific b(x) above.
```js
const check=()=>{
 const gcd=(a,b)=>b?gcd(b,a%b):a;let nChecks=0;
 for(const q of [1,5,8,12,15]){
  const U=q===1?[0]:Array.from({length:q},(_,i)=>i).filter(i=>gcd(i,q)===1),a=U.length+2, data=[];
  for(let n=2;n<=80;n++) if(gcd(n,q)===1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(d=>n%d)) data.push(n%q);
  const list=[...data];for(let n=0;n<7;n++)list.splice(2*n,0,-1);
  const base=(i,j,L)=>{if(i>j)return !base(j,i,L);if(j<a)return true;if(i===0)return true;if(i===1)return L[j-a]===-1;if(i<a)return L[j-a]===U[i-2];return true};
  const get=(L)=>{
   const m=a+L.length,N=2*m+1;
   const out=(i,j)=>{if(i===j)return false;if(i===2*m)return j%2===0;if(j===2*m)return i%2===1;const f=i>>1,g=j>>1;if(f===g)return i%2===0;return base(f,g,L)!==Boolean((i^j)&1)};
   for(let v=0;v<N;v++){let d=0;for(let w=0;w<N;w++)d+=+out(v,w);if(d!==m)throw Error("regular")}
   return Array.from({length:a-1},(_,j)=>{let k=0;for(let v=0;v<N;v++)if(out(2*(j+1),v)&&out(v,0))k++;return k});
  };
  const Z=get([]);for(let i=0;i<=list.length;i++){
   const L=list.slice(0,i),V=get(L),b=L.filter(t=>t===-1).length;
   U.forEach((u,j)=>{if((V[0]-V[j+1])-(Z[0]-Z[j+1])!==L.filter(t=>t===u).length-b)throw Error("transfer");nChecks++});
  }
 }
 return nChecks;
};
console.log(check());
```
