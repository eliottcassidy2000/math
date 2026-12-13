# Every fixed-spine tiling cube has an induced square-sum realization

**Proved.** For every d≥1, the Boolean cube Q_d is the *induced* graph of square sums on an explicit finite set of distinct positive integers. This applies to the actual single-bit moves in every fixed-Hamiltonian-spine tournament tiling. A recursive graceful spanning caterpillar can then be drawn using the **same moves** and a **second** set of labels. This does not identify square-sum labels with graceful ranks or settle the graceful-tree conjecture.

## 1. What unrooting counts

An n-site fixed-spine tiling is a tournament with the spine 0→1→⋯→n−1 forced. The remaining d=(n−1)(n−2)/2 arcs are independent. Forgetting the marked Hamiltonian path sends these tilings to ordinary isomorphism classes. Its fiber over T consists exactly of the orbits of the ordered directed Hamiltonian paths of T under Aut(T). The action is free: fixing one such ordered word fixes all vertices. Consequently the exact fiber size is H(T)/|Aut(T)|, not H(T) in general.

At order four encode bits 0,1,2 by reversing arcs (0,2), (0,3), (1,3), starting from the transitive orientation. The singletons are masks 0,1,4. Mask 0 is transitive and has (H,|Aut|)=(1,1); the other two are a triangle with a universal sink or source, whose (H,|Aut|)=(3,3). The five masks 2,3,5,6,7 all have score multiset {1,1,2,2}; they are the unique strong four-site class, with (H,|Aut|)=(5,1). To see its rigidity, an automorphism preserves each two-element score class and hence fixes each of its oriented pairs. There is only one strong class: it has a directed Hamilton cycle, and its two remaining diagonal orientations are related by cyclic rotation of that cycle. The count H=5 follows directly by enumerating the ordered paths in mask 2 (0123,1230,1302,2301,3012).

The actual five-mask move graph is the square 2–3–7–6–2 with the pendant edge 7–5. The unrooting map is not a Markov quotient for uniform one-bit flips: the five strong masks have five distinct neighbor multisets relative to the four coarse classes. Their exits to singleton masks are respectively {0}, {1}, {1,4}, {4}, and the empty set. Thus a Markov refinement preserving the named four classes must remember **all five** strong tilings. One more site is not a new census from scratch: append the next forced spine arc and vary its n−1 contacts with the remaining sites. This gives the product Q_(d+n−1)=Q_d × Q_(n−1) before unrooting, and explicitly shows which coordinates deletion of the last spine site forgets.

## 2. The square-sum carrier

Write a bit vector as b, put ε(b)=(-1)^(sum b_i), and set
```
w(t) = 2t(1-t²)/(1+t²)²
x(b) = 1/2 + ε(b) (a + Σ_i w(t_i)(-1)^b_i).
```
The rational rotation with cosine c=(1−t²)/(1+t²) and sine s=2t/(1+t²) has w=cs, so 1±2w=(c±s)². If b and b' differ in precisely position i, the parity signs change; every term cancels except position i. Their sum is exactly 1±2w(t_i), a rational square.

We now *exclude every other pair*, which is essential for an induced model. Give each undesired pair a separate odd witness prime and impose the following local conditions.

* If the Hamming distance is even and positive, set all t_i=0 modulo that prime. The sum becomes 1+2ε(b)a, so prescribe a to make it any nonsquare nonzero residue.
* If the distance is odd and greater than one, the pair sum is 1+2ε(b) Σ_{i:b_i≠b'_i} w(t_i)(−1)^b_i. Select two differing coordinates. Put t=±1/3 in each to make both signed contributions +12/25, and put all remaining t=0. The result is 73/25. Use a prime at which 73 is a nonsquare, excluding 2, 3, 5 and 73. Infinitely many such primes follow, for example, by quadratic reciprocity: choose an odd positive integer N prime to the finitely many previously excluded primes and a quadratic nonresidue modulo 73 using the Chinese remainder theorem. Some prime factor q of N is then a nonresidue modulo 73, and (73|q)=(q|73)=-1.

All these local rational evaluations are integral at their witness prime. The Chinese remainder theorem combines the residues of a and all t_i. It also allows independent real approximation: take a large common denominator L congruent to 1 modulo the product of the witness primes, and choose each numerator in its prescribed residue class closest to L times its real target. Choose small real weights with pairwise distinct signed subset sums, and choose a>Σ|w_i| with a+Σ|w_i|<1/2. These are open conditions; the map w(t) has derivative 2 at 0, so they are available. The a inequality separates the two parity classes, and distinct signed sums separate labels within each class. Approximate closely enough to keep all labels positive and distinct. A rational sum that is integral and a nonsquare unit at a witness prime cannot be a rational square. Finally multiply the labels by the square of a common denominator to make all labels positive integers, preserving square and nonsquare sums. This completes the induced realization at every d.

The proof constructs each finite cube; it does not claim coherent integer labels for an infinite ambient induced cube or bounds for the smallest interval containing the labels.

## 3. An exact eight-site example and the graceful tree

In mask order 0 through 7, square-sum labels are:
```
22851, 14785, 9549, 2115, 2113, 9551, 14787, 22849
```
For the five-mask subgraph, the square with pendant is therefore preserved: a nonedge is not inadvertently filled. On the spanning path 5–7–3–2–6 give the *other* label sequence 0,4,1,3,2. Its differences are 4,3,2,1. The arithmetic labels are not asserted to be a graceful ranking.

For all d, use a reflected Gray path on one (d−1)-dimensional half and hang each vertex's corresponding vertex in the other half as one leaf. This spans Q_d. In edge order list the first leaf edge, the first spine edge, the next leaf edge, the next spine edge, and so on. Consecutive edges share a vertex and introduce exactly one new vertex. Give one bipartition increasingly small labels starting with 0, and the other decreasingly large labels starting with 2^d−1, as vertices are discovered. There are 2^(d−1) of each parity, so there are no repetitions. Each edge difference decreases by one from the preceding edge, giving all lengths 2^d−1 down to 1. This is a genuine graceful spanning **tree**, with branches once d≥3; every one of its edges also has a square sum in the construction with the separate arithmetic labels.

This makes exact the distinction in the [old square-sum/Pythagorean bridge](../05-knowledge/results/square_sum_ppt_bridges_20261019.md): the incidence structure can support both labelings, but rank compression is not an arithmetic map. It also differs from the [older balanced contact-tree construction](../05-knowledge/results/square_sum_balanced_contact_trees_20261019.md), which imposes arithmetic on a tree without controlling every nonedge; here each nonedge of an entire structured cube is excluded.

### Eight-site replay

```js
const x=[22851,14785,9549,2115,2113,9551,14787,22849];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)
 if(Number.isInteger(Math.sqrt(x[i]+x[j]))!==[1,2,4].includes(i^j))throw Error([i,j]);
for(let m=0;m<8;m++){
 const win=(i,j)=>i>j?!win(j,i):j===i+1||!(m>>(i===0?j-2:2)&1);
 const P=[];
 function go(w){if(w.length===4){P.push(w);return;}
   for(let j=0;j<4;j++)if(!w.includes(j)&&(!w.length||win(w.at(-1),j)))go([...w,j]);}
 go([]);
 if(P.length!==[1,3,5,5,3,5,5,5][m])throw Error(m);
}
```
