# Circular chord tilings and a shell-resolved metagraph

Two different circles belong in the framework. The circumference is a port-address circle; the disk is a cutoff in the *space of permissible displacements*. Both use midpoint plus direction, but they answer different questions.

## A. A tournament with a circular spine

Put n=2h+1 vertices on Z/n, with rotation order marked but no origin. Every edge has the unique address (m,d) where m=(i+j)/2 mod n and d is the short cyclic gap in {1,…,h}. Positive d orients the reference arrow i→i+d, with i=m−d/2. There are n cells in each radius ring. This is an exact rotation-equivariant rearrangement of the triangular chord chart, not a new encoding with more raw bits. Fixing the positive first ring gives a directed Hamiltonian cycle, leaving s=h−1 rings and exactly ns=n(n−3)/2 free bits. Cutting at a marked gap produces the old directed spine: in that chart the one deleted wraparound arc is an extra bit, not one per ring.

For even n there is an exceptional diameter ring of n/2 edges (all other rings have n). Its sign can be stored as s_i for the arrow i→i+n/2, but s_(i+n/2)=−s_i. This antipodal ring is an honest twisted sign register: half-turn swaps the endpoints and no full rotation-invariant choice of orientations on that ring exists.

## B. The circular metagraph

Keep three distinct moves:
1. a one-chord edit changes one cell, with its radius and phase as an edge label;
2. the old “line” pairs a presentation with the complement of *all free bits* (the antipodal pair in the half-radius sign sphere before quotient);
3. physical rotation forgets the origin, and reflection with converse restores the orientation of the fixed cycle. On (m,d), this last involution sends m↦−m without complementing the bit.

Make rotation-orbits the vertices of a two-color metagraph. Pair each with its free complement; call the line blue if its endpoint orbits are mirror-invariant, black otherwise. The endpoints have the same classification since reflection commutes with complement. For odd n and at least one free ring, no complement fixes a rotation class, since an equation r^k x=bar x would give x=bar x after an odd number of iterations. No reflected orbit can equal the *complement* orbit either: every angular reflection r^k tau has a fixed site on every ring, which cannot be complemented. Thus a black line always has a distinct reflected partner, whereas a blue line is invariant with both endpoints individually invariant.

Burnside counts the rotation-orbit vertices exactly:
 A=(1/n)sum_(k=0)^(n−1) 2^(s gcd(n,k)).
The number of those vertices fixed by reflection is B=2^(s(n+1)/2). To see this, the number of mirror-fixed orbits is (1/n) sum_g |Fix(g tau)|: an invariant orbit of size u contributes u times its stabilizer size n/u, and the other orbits give zero. Each odd-n angular reflection fixes one position in each ring, with (n−1)/2 transposed pairs in that ring. Hence there are B/2 blue and (A−B)/2 black lines. At n=5 there are 8 presentations modulo rotation, all reflective, giving 4 blue and 0 black lines. At n=7 there are 2344 vertices, 256 reflective, giving **128 blue and 1044 black** lines. The 1044 black lines have 522 distinct reflection pairs.

The marked cycle matters. If one wants the old unmarked isomorphism-class metagraph as well, merge cycle-preserving classes afterward by ordinary tournament isomorphism, keeping the underlying ports and colored lines. A tournament T has n·HC(T)/|Aut(T)| fixed labeled-cycle presentations; the corresponding rotation quotient counts Aut(T)-orbits of its Hamiltonian cycles, not simply HC(T)/|Aut(T)|. Automorphisms can stabilize a cycle by rotation. The above counts are for circular presentations, not for unmarked isomorphism classes.

## C. A relative phase survives all one-ring counts

At n=7 use the all-positive chart with d=1 fixed and d=2,3 free. Reverse the d=2 chord centered at 0, and reverse the single d=3 chord centered at m. At m=0 and m=2 the two rings have identical separate Fourier magnitudes (one mark against identical background per ring), identical total direction counts, and twelve directed triangles each. But they have respectively
   (Hamiltonian paths, Hamiltonian cycles)=(135,12) and (131,11).
Even recording the full separate necklaces and the directed triangle total has forgotten something global. What survived in the full board was a phase between rings. In start coordinates A_d(i)=indicator(i→i+d), the directed triangle readout is
   tr(A³)=sum_i sum_{d,e} A_d(i) A_e(i+d) A_(-d−e)(i+d+e).
It is a three-ring comparison with forced shifts, not a count of occupied cells. A Hamiltonian condition records more than this sum. This is the circular analog of retaining the indexed path pair rather than summing the moment first.

## D. The literal Gauss circle metagraph

Take G=(Z/M)² for an odd M>3R. Vertices of an underlying graph are points of this torus, with all un-oriented edge displacements satisfying 0<|v|≤R using representatives in Z² without wrapping. Orientation choices give a circularly cutoff family of pairwise relations. Every pair has the exact address
   (midpoint m, displacement {v,−v}).
For each allowed displacement class there are |G| slots indexed by the midpoint. At a squared radius shell r², the count of new displacement classes is half the number of Gaussian integer vectors of norm r². Thus Gauss' N(R) is exactly **twice the number of angular channels plus one**, and the raw dimension is D(R)=|G|(N(R)−1)/2. Before symmetry quotients, one-cell moves form a hypercube Q_(D(R)); adding a shell takes a Cartesian product with the cube on its new cells. Global complement matches antipodal sheets. After quotienting spatial translations, relative phase survives exactly as in the two-ring example. Reflection colors require a declared spatial symmetry and, if its action reverses a directional representative, that sign is transported too. Replacing the square lattice by Z[omega] changes the direction norm and boundary stabilizers but not the midpoint construction.

This does not estimate Gauss' discrepancy: it puts it in a metagraph invariant. For comparison, before quotient
   log₂(number of states) − |G|(pi R²−1)/2 = |G|(N(R)−pi R²)/2.
A higher readout captures arrangement rather than channel count. Let A_R be the symmetric adjacency matrix of the underlying (not yet oriented) disk graph. Then (A_R³)_(m,m) equals the count of ordered u,v in Z² with 0<|u|,|v|,|u+v|≤R. No wrapping since M>3R. At squared radii 1 and 2 it is 0 and 24. In general,
   (A_R³)_(m,m) = (pi²−3pi sqrt(3)/4) R^4 + O(R³).
Proof: lattice-count the dilation R of the convex body {(u,v) in R⁴: |u|,|v|,|u+v|≤1} using unit cubes; only an O(R³) boundary layer matters, while removing zero vectors costs O(R²). At fixed |u|=r the cross-section is the overlap of two unit disks separated by r. Integrate its area [2 arccos(r/2)−r sqrt(4−r²)/2] against 2pi r dr from 0 to 1 to get the stated constant. Thus the limiting closing fraction for a pair of independently selected moves is 1−3sqrt(3)/(4pi). The Gauss count controls how many channels exist, while a genuine extra geometric statistic controls how often they close triangles.

## Replay
```js
function census(){
const mod=(a,n)=>(a%n+n)%n,pop=a=>{let k=0;while(a){a&=a-1;k++}return k};
function board(n,Z){const R=Array(n).fill(0);for(let i=0;i<n;i++)R[i]|=1<<((i+1)%n);for(let d=2;d<=(n-1)/2;d++)for(let m=0;m<n;m++){let a=mod(m-((n+1)/2)*d,n),b=mod(a+d,n);if(Z[d-2]>>m&1)R[b]|=1<<a;else R[a]|=1<<b;}return R;}
function counts(R){let n=R.length,h=0,z=0,t=0;function walk(a,left,root){if(!left){if(root===0&&(R[a]&1))z++;h++;return;}
for(let v=R[a]&left;v;v&=v-1){let bit=v&-v;walk(31-Math.clz32(bit),left^bit,root);}}
for(let u=0;u<n;u++)walk(u,((1<<n)-1)^(1<<u),u);
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(R[i]>>j&1)for(let k=0;k<n;k++)if((R[j]>>k&1)&&(R[k]>>i&1))t++;
return [h,z,t/3];}
function canon(n,Z){let full=(1<<n)-1, T=Z.slice(),s=2**(n*Z.length);for(let a=0;a<n;a++){s=Math.min(s,T.reduce((u,v,k)=>u+(v<<(n*k)),0));T=T.map(v=>((v<<1)|(v>>(n-1)))&full);}return s;}
function reflected(n,Z){return Z.map(a=>Array.from({length:n},(_,m)=>((a>>m)&1)<<mod(-m,n)).reduce((u,v)=>u|v,0));}
let out=[];for(let n of [5,7]){let s=(n-3)/2,F=(1<<n)-1,keys=new Set(),B=new Set();
for(let a=0;a<1<<(s*n);a++){let Z=Array.from({length:s},(_,i)=>(a>>(i*n))&F),k=canon(n,Z);keys.add(k);if(k===canon(n,reflected(n,Z)))B.add(k);}
out.push([n,keys.size,B.size,(keys.size-B.size)/2]);}
return {out,samples:Array.from({length:7},(_,i)=>[i,counts(board(7,[1,1<<i])),canon(7,[1,1<<i])])};
}
console.log(census());
function circular(R2){const r=Math.floor(Math.sqrt(R2)),V=[];for(let a=-r;a<=r;a++)for(let b=-r;b<=r;b++)if(a*a+b*b<=R2&&(a||b))V.push([a,b]);let T=0;for(let [a,b] of V)for(let [c,d] of V){let s=(a+c)**2+(b+d)**2;if(s>0&&s<=R2)T++;}return [R2,V.length+1,V.length/2,T];}
console.log([1,2,4,5,9,16,25,100,400].map(circular));
```

[Background on circle discrepancy](https://arxiv.org/abs/1709.04340); [Gilbert–Riordan on periodic symmetries](https://projecteuclid.org/euclid.ijm/1255631587). Related repository notes: [the hexagonal 4/3](hexagonal_four_thirds_pollock_cubic_prime_gate_20261208.md), [the boundary transfer quartet](three_plus_one_marked_boundary_transfer_20261208.md), [the prime clock geometry](collatz_19_tournament_six_seven_gate_20261208/PRIME-CLOCK-DIMENSION.md).
