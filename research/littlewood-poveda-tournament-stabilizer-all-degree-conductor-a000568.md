# Actual tournament stabilizers remove the binary unmarked obstruction: exact conductor census

2026-12-22. Continue the finite marked-decoder transfer from [Poveda's paper](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), Lemma 2.17, and the [full S_n scalar ideal](https://github.com/eliottcassidy2000/math/commit/55a14b8cbe007082c07f9f3652e962e088972662). Here the group is the actual automorphism group of a tournament, not all permutations acting on a fixed board.

## Common all-degree conductor
For any finite permutation group G acting on vertex set V with orbit lengths d₁,...,dᵣ, let d=gcd(d₁,...,dᵣ). The set of integral scalars c admitting G-equivariant retractions from all augmented exterior chain degrees onto cycles (acting there by c) is exactly dZ; over a commutative coefficient ring R it is the ideal (d₁,...,dᵣ)R=dR.

Necessity already holds in degree 1: if P:C₁→ker ε acts by c on ker ε, then c id−P vanishes on ker ε and factors through ε:C₁→R. The descended map sends 1 to an invariant vector w with ε(w)=c. Invariant vectors are exactly those constant on vertex orbits, so c=Σdᵢ aᵢ. Conversely take any such w; wedging w gives ∂U_w+U_w∂=c id in every degree, and ∂U_w is the desired scaled retraction. This establishes the common all-degree conductor, not necessarily each individual degree's smallest scalar for a smaller subgroup.

For an actual tournament, an involution cannot be an automorphism: it would swap two vertices of a directed arc. By Cauchy's theorem the finite automorphism group has odd order, hence all vertex orbit sizes are odd. Thus **every tournament, even of even order, admits a full automorphism-equivariant binary splitting**. The earlier obstruction at even n is for a board-independent S_n action; it disappears on the tournament groupoid, where a decoder can depend on the physical board and be transported between isomorphic boards. This is a sharp information distinction, not just a new averaging bound.

For each n, the possible common conductors are exactly the odd divisors of n. One direction follows from the orbit-size sum. Conversely, for any odd d|n, order n/d blocks transitively, with each inner block a vertex-transitive cyclic tournament of order d (d=1 is allowed). Different blocks have disjoint outdegree levels, so are individually preserved. Each has a transitive cyclic automorphism action, thus every orbit has length d. Hence the universal worst conductor at order n is exactly its odd part, whereas for one fixed tournament it can be much smaller.

An equivalent structural test: p divides d iff a Sylow p-subgroup of Aut(T) acts without a fixed vertex. A G-orbit of prime-to-p size necessarily has a fixed point under that Sylow subgroup; conversely a Sylow-fixed vertex has prime-to-p orbit size. No implication from the binary count of tournament classes alone is used.

## A000568 refine by the exact all-degree conductor
Independent canonicalization through n=8 (add one vertex to every previous representative, canonicalize over sorted degree classes, recover all attaining permutations and their vertex orbits) produces:
```
n     classes    d=1   other d
1         1        1
2         1        1
3         2        1   3:1
4         4        4
5        12       11   5:1
6        56       53   3:3
7       456      454   7:2
8      6880     6880
```
At six, all three obstructed iso classes have orbit sizes (3,3), with automorphism orders 3,9,3. At seven, the two obstructed classes have group orders 7 and 21 and are vertex-transitive. Binary splitting remains available in all rows. Over F₃ at n=6 precisely those three classes block a common unit scalar.

## Signed anchor height is a separate cost
The augmentation condition can require negative weights even when d=1. If there are exactly two orbit sizes a=dA,b=dB with coprime A,B>1, let u be the least positive inverse of A mod B, v the least positive inverse of B mod A. The minimal total absolute vertex weight achieving augmentation d is
[
d\min(2Au-1,2Bv-1).
]
Indeed one of the two weighted orbit contributions must be negative. Choose the positive one first; all solutions differ by multiples of AB, so its minimum positive size is Au or Bv, respectively. The other contribution equals d minus that one. If one of A,B is 1 the cost is d. In particular the (3,5) orbit split at n=8 can have d=1 but the integral signed anchor costs 11 in l1 mass (two positive weight units per vertex on the three-orbit, one negative on the five-orbit). This is a height for invariant wedge anchors, not a theorem that every kind of decoder must have the same norm.

## Three archival transfers
- [THM-3447 regular-group inverse-pair parity](https://github.com/eliottcassidy2000/math/blob/363bc4ad45fabb006ef7fc1849a18414d6f171b2/04-computation/regular_group_orbit_tournament_parity_thm3447.py) uses inverse pairs to distinguish the actual odd group action from an arbitrary regular orientation. That is why binary averaging over a tournament's stabilizer is possible.
- [Two marked Witt lines and squareclass height](https://github.com/eliottcassidy2000/math/blob/363bc4ad45fabb006ef7fc1849a18414d6f171b2/research/heraclitus-witt-two-fixed-lines-squareclass-height.md) separates solvability from a signed integral height budget. Here orbit sum gcd gives solvability; the minimal signed weights are a different exact cost.
- [Wang real-power two-anchor Gram board](https://github.com/eliottcassidy2000/math/blob/363bc4ad45fabb006ef7fc1849a18414d6f171b2/research/wang-real-power-second-moment-two-anchor-tournament.md) recovers the actual missing coefficient only after retaining anchor geometry; our full relabeling obstruction similarly changes when the physical board's stabilizer is retained.

This extends the covering-versus-decoding dictionary to a precise A000568 refinement and prime-specific finite obstruction, not to Poveda's large-cardinal conclusion or an absolute shtuka.

## Exact replay
```js
function gcd(a,b){while(b){let t=a%b;a=b;b=t}return a}
function classify(A,n,computeOrbits=false){
 const deg=A.map(x=>{let k=0;while(x){x&=x-1;k++}return k}),blocks=[];
 for(let d=0;d<n;d++){let b=deg.map((v,i)=>v===d?i:-1).filter(i=>i>=0);if(b.length)blocks.push(b)}
 let p=[],min=Infinity,best=[],first=null;function recBlock(k){if(k===blocks.length){let code=0,bit=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if((A[p[i]]>>p[j])&1)code+=bit;bit*=2}if(code<min){min=code;first=p.slice();best=computeOrbits?[p.slice()]:[]}else if(code===min&&computeOrbits)best.push(p.slice());return}
 let b=blocks[k];function per(used){if(used===(1<<b.length)-1){recBlock(k+1);return}for(let i=0;i<b.length;i++)if(!(used>>i&1)){p.push(b[i]);per(used|1<<i);p.pop()}}per(0)}
 recBlock(0);let orbit=null;
 if(computeOrbits){let lab=Array.from({length:n},(_,i)=>new Set);for(let b of best)for(let i=0;i<n;i++)lab[first[i]].add(b[i]);let s=[];for(let i=0;i<n;i++)if(i===Math.min(...lab[i]))s.push(lab[i].size);orbit={d:s.reduce(gcd),sizes:s.sort((a,b)=>a-b),aut:best.length}}
 return{min,orbit};}
function dec(n,x){let A=Array(n).fill(0),bit=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(Math.floor(x/bit)%2)A[i]|=1<<j;else A[j]|=1<<i;bit*=2}return A}
let keys=[0],stats=[];for(let n=1;n<=8;n++){if(n>1){let seen=new Set;for(let k of keys){let A=dec(n-1,k);for(let m=0;m<(1<<(n-1));m++){let B=[...A,0];for(let i=0;i<n-1;i++)if(m>>i&1)B[i]|=1<<(n-1);else B[n-1]|=1<<i;seen.add(classify(B,n).min)}}keys=[...seen]}let hist={},orbits={},examples={};for(let k of keys){let o=classify(dec(n,k),n,true).orbit;hist[o.d]=(hist[o.d]??0)+1;let z=o.sizes.join(",");orbits[z]=(orbits[z]??0)+1;if(o.d>1){(examples[o.d]??=[]).push({key:k,o})}}let row={n,total:keys.length,hist,orbits,examples};stats.push(row);console.log({n,total:keys.length,hist,ex:examples})}return stats;
console.log(stats.map(x=>({n:x.n,total:x.total,hist:x.hist})));
```
