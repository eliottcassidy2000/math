# Complete multigraph orientations: exact modular score radius and strong-cut tariff

2026-12-23. General mathematical reading: [crypto-notes 000215, modulo orientations from networks, introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/tex/intro.tex). It develops a spanning-tree/electrical sufficient condition for arbitrary compatible modular outdegrees, with integer boundary rounding. This note specializes to the complete multigraph, giving an exact all-parameter discrete threshold rather than a general sufficient bound. It extends Riemann's complete simple tournament threshold [seminar result](https://app.slack.com/archives/C0CR5PHT4LR/p1797987129412229).

Let n>=2, b>=1, m>=1. Replace each unordered pair of n labelled vertices by b parallel independently orientable edges. This is the b+1-option analogue of a tournament: an edge-slot pair permits 0,...,b arcs in a specified direction. Prescribe an arbitrary labelled outdegree residue vector modulo m whose sum agrees with b*binom(n,2) modulo m.

**Exact universal realization criterion:** every such residue vector is realizable iff
  b n >= 2m-1,
or
  b n = 2m-2 AND (b is even OR n=2).
This includes b=1, m>=3 threshold n=2m-1 and b=1,m=2 threshold n=2. The exceptional even multiplicity really shifts the boundary by another integer.

**Exact universal directed cut strength:** if D=bn-2m>=0, the largest guaranteed number of outgoing edges on every nonempty proper cut, uniformly over all compatible residue vectors, is
  J = ceil((n-1) D/(2n)).
A strong orientation therefore exists for EVERY vector exactly when bn>=2m+1. At the additional universal-but-subcritical rungs D=-1,-2 there is a compatible vector that cannot be realized strongly. This is a sharp continuous/discrete capacity dictionary; it does not assert a Hamilton-path count for these orientations.

## 1. Marked optimal lift is a majorization minimum

Let S=b*n*(n-1)/2 and mu=S/n=b(n-1)/2. Lift a compatible residue vector to integers d_i summing to S. If d_i-d_j>m, replace d_i by d_i-m and d_j by d_j+m. This preserves each labelled residue and the total, decreases squared norm, and makes the score vector less spread in the majorization order (a Robin Hood transfer no larger than the difference). The process terminates at a balanced lift max d-min d<=m.

All balanced lifts of the same residue vector and sum have the same sorted multiset. In fact if two balanced lifts x,y differ, choose i where x_i-y_i>=m and j where x_j-y_j<=-m. Since y_i-y_j>=-m and x_i-x_j<=m, both extremes must be equal and the coordinate changes are exactly +/-m. Swapping those two x entries fixes both discrepancies, retains residues and balance, and reduces the number of discrepancies. Iterate. Thus smoothing any arbitrary lift yields the same ordered score list, and the balanced lift is majorized by every other lift. Labels need not be forgotten: the actual balanced coordinate tuple is the chosen lift.

For this complete multigraph a tuple d is an outdegree vector exactly when its total is S and every subset of t vertices has sum >=b*binom(t,2). Equivalently every centered top-subset sum is <=b*t*(n-t)/2. For a short self-contained proof, route one unit from each undirected physical edge to one of its endpoints and require vertex i to receive exactly d_i units. The integral network flow cut criterion says precisely that the total demand in each subset covers all its internal edges; total equality forces all demands to be met. The chosen endpoint is the tail of the edge. For any orientation with a given score vector, outgoing cut size is exactly sum_(i in subset)d_i - b*binom(t,2). Therefore these score inequalities also characterize a guaranteed minimum outgoing cut size j simply by adding j to every proper nonempty subset lower bound. Because smoothing reduces majorization, if a balanced lift fails any uniform cut inequality, no other lift of that labelled residue class can repair it.

## 2. Sharp rounding of the balanced score polytope

For the balanced vector, put z=mu-min_i d_i. It lies in mu+Z, in [0,m]. For any subset of t vertices its centered sum is no more than
  min(t(m-z),(n-t)z).
This uses simultaneously the upper coordinate bound m-z and the zero centered total. As a function of z the expression is tent-shaped, peaking at z=tm/n with height tm(n-t)/n. On the lattice mu+Z its maximum is exactly
  tm(n-t)/n - min[(n-t)delta, t(1-delta)],
  delta=frac(tm/n-mu).
The maximum is sharp over balanced score vectors: for an allowed lattice minimum v=mu-z, if t(v+m)<=S-(n-t)v, fill the designated t coordinates at v+m and distribute the remaining integer sum among the other n-t coordinates in [v,v+m]. Otherwise fill the other n-t at v and distribute the designated total among the t coordinates. The possible top sum is exactly the stated tent value. If a lattice neighbor lies outside [0,m], its tent value is nonpositive and cannot be the witness of a violated positive cut bound.

Set Delta=2m-bn. Real modulo orientation bounds suffice if Delta<=0. If Delta>0, the precise condition for each t is
  Delta*t/(2n) <= delta <= 1-Delta*(n-t)/(2n).
If Delta>=3, this interval is empty; the preceding sharp construction yields a balanced integral counterexample with the correct total, hence an incompatible-to-orient residue class by majorization.

If Delta=1, b and n are both odd, and mu integer. For t even, delta=t/(2n), while for t odd, delta=(1/2)+t/(2n). These are exactly the left and right permitted endpoints, respectively. Thus the complete multigraph is universally realizable at that odd rung.

If Delta=2, the interval collapses to the point t/n. Now
  delta=frac[b(t-n+1)/2+t/n].
This equals t/n for every t precisely if b is even or n=2. For odd b and n>=3, at least one proper t makes b(t-n+1) odd, hence a violating balanced vector. These arithmetic cases exhaust the possibilities and prove the exact universal threshold.

## 3. Uniform strong cuts and optimality

Put D=bn-2m>=0. Before using discrete rounding the tent bound already implies each outgoing cut has at least D*t*(n-t)/(2n) capacity. Its size is an integer, so every proper cut has at least ceil(D*(n-1)/(2n)) arcs out. Applying the same fact to the complement ensures the same number in the opposite direction.

This lower bound is exact uniformly over all compatible residue vectors: construct a balanced integral lift with one coordinate
  d_min=ceil(mu-(n-1)m/n)=ceil((n-1)D/(2n)).
All remaining n-1 coordinates can be filled in [d_min,d_min+m] to reach S, because d_min<=mu and the total fits by definition of the ceiling. For that residue vector any other lift majorizes this one, so its smallest coordinate is <=d_min. In particular no orientation in the class has larger uniform outgoing cut capacity: a singleton cut already blocks it. The largest guaranteed strength is therefore exactly J. At D=0 the witness has a zero degree. At Delta=1 and allowed Delta=2 the tent maximum attains the orientation bound for some t, so the associated residue class has an unavoidable zero cut. This also proves the exact universal strong-connectivity threshold.

## 4. Exact small replay
The following independent enumeration computes every labelled outdegree tuple by orienting parallel pairs, then optimizes minimum outgoing cut separately inside each residue class. The 84 parameters n=2..5, b=1..3, m=1..7 all agree with the criterion and the cut-strength formula.
```js
for(let n=2;n<=5;n++)for(let b=1;b<=3;b++){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let d=Array(n).fill(0),table=new Map();
 function rec(t){if(t===E.length){let key=d.join(",");if(table.has(key))return;
  let min=Infinity;for(let mask=1;mask<(1<<n)-1;mask++){
   let s=0,k=0;for(let i=0;i<n;i++)if(mask>>i&1){s+=d[i];k++}
   min=Math.min(min,s-b*k*(k-1)/2)}
  table.set(key,min);return}
  let [i,j]=E[t];for(let a=0;a<=b;a++){d[i]+=a;d[j]+=b-a;rec(t+1);d[i]-=a;d[j]-=b-a}}
 rec(0);
 for(let m=1;m<=7;m++){
  let seen=new Map();for(let [key,sl]of table){let r=key.split(",").map(x=>+x%m).join(",");seen.set(r,Math.max(seen.get(r)??-1,sl))}
  let full=seen.size===m**(n-1),pred=b*n>=2*m-1||b*n===2*m-2&&(b%2===0||n===2);
  if(full!==pred)throw Error("threshold");
  if(full&&b*n>=2*m&&Math.min(...seen.values())!==Math.ceil((n-1)*(b*n-2*m)/(2*n)))throw Error("cut");
 }
}
```

## Reading transfer and archive dictionary
The mathematical introduction of 000215 has been inspected at the pinned revision, including its orientation, fractional strength and circular flow statements. This note does not claim to have executed the author's Lean formalization or to extend cryptographic work. The general strength sufficient bound b n>=2m follows from the complete multigraph's tree-packing number bn/2; the discrete score polytope resolves exactly the adjacent boundary rungs and provides a sharp robust directed-cut tariff beyond that threshold. General graph electrical rounding and complete-graph balanced lifting are complementary proofs, not interchangeable assumptions.

Three archive connections: [A24/Leech score lift](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/01-canon/theorems/THM-4752-tournament-scores-in-ii-25-1-backward-length-and-the-a24-deep-hole.md) gives the centered score lattice; [Lorentzian score geometry](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/05-knowledge/results/session28_modular_spectral_20261022/session28-lorentzian/GEOMETRY.md) motivates the norm-minimizing lift; [octahedral cube-slab polar lattices](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/research/weil-octahedral-cube-slab-polar-lattices-tournament-dual-towers.md) distinguishes the discrete multiset from its continuous envelope. The b+1 option model is a concrete response to the long-running question of what replaces binary arcs when each pair has more than two choices.
