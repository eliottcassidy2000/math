# Eight relabelings, the first symmetric prime septuple, and the golden quintic

There are three different readings of a small number: the size of a perfect relabeling orbit, the number of Hamiltonian paths, and the degree or character field of a polynomial. They meet through the action and its stabilizer, not by equating the numbers.

## 1. A sharp Chan–Pak restriction on the eight-state relabeling

Use [the eight-state theorem and its F₈ replay](https://github.com/eliottcassidy2000/math/commit/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72): the smallest moved tournament orbit of a nontrivial perfect permutation image has eight states. The Paley tournament on seven labels realizes it under GL(3,2), with stabilizer of order 21. This is not the number of isomorphism classes of seven-vertex tournaments. Write H(T) for the number of Hamiltonian paths in T.

**Claim.** Let p≥5 be prime, p≠7. Every tournament at H=p is rigid. At H=7p its automorphism group is trivial or C₇. Among all such prime septuples the first that admits sevenfold symmetry is
[
p=593,qquad H=4151.
]
For a realizable rigid height in these two lanes, the smallest moved perfect relabeling orbit is 60 (allow transitive padding to at least five labels). For a board with H=7p and automorphism group C₇ the smallest is 24. Thus the unrestricted eight-state detector does not live at either Chan–Pak atomic height, and the replacement threshold 24 is sharp.

**Automorphism bound.** A tournament automorphism fixing an ordered Hamiltonian path fixes all vertices. Therefore |Aut(T)| divides H(T). An element of order p≥11 has a moved p-cycle, which induces a regular tournament, hence has p(p²−1)/24 cyclic triples. The positive cycle-packing expansion gives H(T)≥1+p(p²−1)/12>7p (see [the earlier group-action proof and its underlying expansion](https://github.com/eliottcassidy2000/math/blob/d3029a28b767d0f0f60575e1d0b1597966b8e977/05-knowledge/results/chanpak_63_group_actions_20261129/GROUPS.md)). At p=5, two moved orbits give at least 15² paths by the orbit-product bound. A single moved orbit is a regular five-vertex module; its ordered path-cover coefficients (15,90,210,240,120) are all divisible by 15. Thus any host with that order-five action also has its height divisible by 15, ruling out 5 and 35. These exhaust the primes under consideration, so at H=p no automorphisms remain, and at H=7p only the possible C₇ remains.

**Where the first sevenfold prime septuple occurs.** If H≤4151 there cannot be two moved seven-cycles, since the two internal counts multiply to at least 175² by the orbit-product bound. With one moved cycle B, each fixed vertex sees all of B uniformly. The eight circulant half-sets on seven labels give just the carousel and Paley modules (by multiplication of residues); their ordered path-cover vectors are
[
(175,1638,6678,15120,20160,15120,5040),quad
(189,1638,6678,15120,20160,15120,5040).
]
In particular **every host with a Paley7 module has height divisible by 63**. That is why the optimal eight-state board itself cannot be used as a module for a prime septuple. The 24-state witness instead uses the carousel.

Contract B to root r in Q. Any strong component of the host containing B has height divisible by seven and at least 175 (paths of a subtournament extend by successive vertex insertion). If H=7p, then all other strong components are singletons, so discard them. We may take Q strong or a single vertex. A single vertex has quotient H/7 equal to 25 or 27; at |Q|=3 the quotient is 309 or 315, from three one-root paths and one two-root word. None is prime.

For strong Q of order ≥4 there are at least five Hamiltonian paths (the [strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) suffices), and **at least two** admissible orders of all outside vertices with two nonadjacent copies of r. To see the second assertion, take a directed Hamiltonian cycle r,v₁,…,v_s,r (s≥3). It already gives one order. If v₂ is an outneighbor of r, start at r,v₂ and end at v_s,r,v₁. If v_(s−1) is an inneighbor, start at v_s,r and end at v_(s−1),r. If neither holds, there is an adjacent pair v_j,v_(j+1) with v_j→r→v_(j+1); insert the second root there in the ordinary order beginning at r. The latter case can only occur for s≥4. This proves H≥5·175+2·1638=4151. The four-site quotient with outgoing masks (2,8,3,5) at root 0 has five one-root and two two-root words and no higher ones. Replacing root 0 by the carousel gives exactly 4151 (direct ten-vertex subset DP below), and 593 is prime. No census cutoff is used to exclude smaller primes.

**From symmetry to orbit size.** The exterior image in a permutation action is perfect; the stabilizer of a tournament divides |Aut(T)|. For a rigid board the smallest nontrivial perfect image has order 60, attained by A₅. If the stabilizer is nontrivial at a prime septuple it has order seven. A nontrivial finite perfect group has order divisible by four (odd order is solvable, and order 2 mod 4 gives a nontrivial regular-action sign). If its order is also divisible by seven but less than 168, the only possibilities are 28,56,84,112,140. Burnside's p^a q^b theorem eliminates the two-prime cases; for 84 and 140 the Sylow 7 subgroup is normal and the quotient is solvable. Thus the orbit has at least 168/7=24 states. Conversely, take a C₇ automorphism and act diagonally by GL(3,2) on its moved 7-cycles, matching its generator with the Singer translation on each. Fix the other vertices. The GL stabilizer has exactly seven elements by the height bound; hence the orbit has 24 states. The A₅ and GL actions are realized by the Alexander exterior (elementwise commutator extension; see the eight-state source). In the Chan–Pak problem itself [prime and septuple reduction and paired tails](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) remain a separate absolute-height problem: the orbit bound neither constructs an arbitrary p or 7p nor amplifies one from the other.

## 2. The exact golden connection is a character, not the quintic degree

The four-to-five exterior threshold is the first non-solvable permutation degree: S₄ is solvable, while A₅ can register a perfect loop on five labels. The [archived golden Dickson pair](https://github.com/eliottcassidy2000/math/blob/69fa13d48790a5aab607075e98043ef0e118b217/05-knowledge/results/golden_colors_quintic_euler_20261203/README.md), D₅(x)=3 and D₅(y)=7 with y=x²−2, instead has **solvable** common group C₅⋊C₄, with four cyclic tournament phases and four Euler trace streams. The horned exterior perfect group has no nontrivial map into that affine group. Thus five roots alone do not imply a nontrivial exterior read or nonsolvability. The older Hecke GRH target for that Euler stream is still an analytic cancellation question, not an implication of this finite-group comparison.

There is nonetheless a literal golden ratio in the *nonsolvable* read. Let W be the four-dimensional sum-zero representation of A₅ on its five labels. In a rational basis its Euclidean Gram determinant is 5 (basis e_i−e₅). On ∧²W the two Hodge-star halves are three-dimensional and split over Q(√5). A 5-cycle rotates W in two planes by 2π/5 and 4π/5, so the traces on the halves are 1+2cos of their sum and difference. The unordered values are **φ and 1−φ**. Squaring the cycle exchanges the two values (the two nontrivial 5-cycle classes in A₅); the plain five-label permutation trace cannot distinguish them. Their fourth powers add to **7**, the same golden trace Tr(φ⁴) recorded in the earlier Dickson/color session. This gives a numerical identity with exact representation content, but is not the missing height 7 of Chan–Pak.

Catalog distinction: the 8-state relabeler GL(3,2) and the 5-label detector A₅ are nonisomorphic simple groups. If a loop representation surjects onto both, its image in their product is the full product: a proper subdirect product would yield a shared nontrivial quotient. It therefore takes exactly 8·5=40 joint states to retain the two coordinates when each is in its smallest transitive orbit (or 8·12=96 for a regular pentagon-board orbit instead of one root label). This is a joint marked-state count, not a new minimum sheet count for one loop.

## Exact path checks

```js
function fromSteps(n,D){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>D.includes((j-i+n)%n)?1<<j:0).reduce((a,b)=>a|b,0));}
function cover(A){const n=A.length,C=Array(n).fill(0);
 function go(mask,last,cuts){if(mask===(1<<n)-1){C[cuts]++;return}
 for(let j=0;j<n;j++)if(!(mask>>j&1)){
  go(mask|(1<<j),j,cuts+1);
  if(A[last]>>j&1)go(mask|(1<<j),j,cuts);
 }}
 for(let i=0;i<n;i++)go(1<<i,i,0);return C;}
function hp(A){const n=A.length,L=1<<n,P=Array.from({length:L},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)P[1<<i][i]=1;
 for(let s=1;s<L;s++)for(let i=0;i<n;i++)if(P[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(A[i]>>j&1))P[s|1<<j][j]+=P[s][i];
 return P[L-1].reduce((a,b)=>a+b,0);}
const B=fromSteps(7,[1,2,3]),G=fromSteps(7,[1,2,4]),F=fromSteps(5,[1,2]),Q=[2,8,3,5];
const f=[...B.map(r=>r|1<<7),1<<9,(1<<7)-1|1<<7,(1<<7)-1|1<<8]; // map quotient 1,2,3 to 7,8,9
const p=593;
if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))throw Error("prime");
if(hp(f)!==4151)throw Error("count: "+hp(f));
if(cover(B).join()!=="175,1638,6678,15120,20160,15120,5040"||
cover(G).join()!=="189,1638,6678,15120,20160,15120,5040"||
cover(F).join()!=="15,90,210,240,120")throw Error("vectors");
console.log({f,H:hp(f)});
```
