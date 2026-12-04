# 120 as an order, an orbit, a period, and a denominator

This survey continues the repository's [120 and fifty-address audit](../120_symmetry_and_fifty_moore_addresses_20261130/README.md), [Pisano comparison](https://github.com/eliottcassidy2000/math/commit/534f76cfbc630c2a3d49af11328775f4256701b0), [six-sheet tournament construction](../six_sheet_tournament_cubes_20261128/README.md), and [golden quintic and Artin deformations](../golden_quintic_calegari_artin_neighbors_20261204/README.md). The new claims are the simultaneous combinatorial readout, a prime-packet enumeration, and an all-depth normalizer classification for the golden refinement. Other links are sourced or explicitly numerical. No implication about Chan–Pak, degree 57, or GRH is claimed.

## 1. Same chambers, different observables: an exact S5 construction

For a word \(w=(a_0,\ldots,a_4)\) listing the five ground labels, construct three objects.

1. The transitive tournament \(a_i\to a_j\) for \(i<j\). These are \(5!=120\) labeled realizations of **one** tournament class, and the vertices of the four-dimensional permutohedron, not the sizes of Hamiltonian fibers.
2. A rooted cyclic tournament with root \(a_0\), where \(a_i\) beats \(a_{i+1}\) and \(a_{i+2}\) modulo five. The out-neighbors of the root are ordered by their mutual arc, as are its in-neighbors, recovering the word.
3. A directed rooted pentagon of the Petersen graph \(KG(5,2)\) with duads \(E_i=\{a_i,a_{i+2}\}\), read in the order \(i=0,\ldots,4\).

The third map is a bijection. Each neighboring pair of duads is disjoint. Conversely in a Petersen pentagon no two nonconsecutive sites are disjoint, since a chord would create a triangle, impossible on five ground labels. Each ground label occurs at most twice in the five duads because consecutive occurrences are prohibited around the pentagon. Thus all five occur twice and the inverse is \(a_i=E_i\cap E_{i-2}\). All three constructions are equivariant under relabeling. The cyclic tournament model is the same 120-state model indexed by six golden-type packets in the [Calegari synthesis](../golden_quintic_calegari_artin_neighbors_20261204/README.md). This identifies its marked states with actual marked pentagons, not just an equal-size set.

The quotients form the chain
\[
S_5\longrightarrow S_5/C_5\longrightarrow S_5/D_{10}\longrightarrow S_5/(C_5{:}C_4)
\]
of sizes \(120,24,12,6\) (\(D_{10}\) has order ten). Forget the root, then forget the cyclic direction, then retain only the pair of complementary pentagons. The complementary pentagon has duads \(\{a_i,a_{i+1}\}\), with its own cyclic graph order. A step-two relabeling of the cyclic coordinates exchanges this pentagon with the first. On the tournament side the middle quotient identifies converse after forgetting the root. The full affine normalizer is generally not an automorphism group of an individual tournament; the first two maps organize different observables on a common chamber set.

**An equivariant bijection need not preserve edit costs.** In the carousel tournament on \(p=2h+1\) cyclic sites, transposing positions at shorter cyclic distance \(d\le h\) changes exactly \(4d-1\) arcs. The two out-neighborhoods differ at \(2d\) sites, one of which is a swapped endpoint; on each of the other \(2d-1\) sites two comparisons flip, and the mutual comparison flips once. In particular adjacent-order swaps cost one arc in the transitive model and three in the carousel model. A graph or covariance statistic should be transferred only after checking this distortion.

## 2. Prime packets: a reusable Burnside recursion

Let \(p\) be odd prime, \(h=(p-1)/2\), and declare one winner from each inverse pair \(\{x,-x\}\) of nonzero differences. The \(2^h\) choices are all translation-invariant tournament orientations, and \(\mathbb F_p^\times\) permutes them. A multiplier of order \(d\) fixes no orientation when \(d\) is even: a power is \(-1\), reversing every choice. For odd \(d\), it has \(h/d\) orbits on inverse pairs and exactly \(2^{h/d}\) invariant choices. Thus the number of phase classes with the translation subgroup retained is
\[
 {\cal C}(p)=\frac1{p-1}\sum_{\substack{d\mid h\\d\text{ odd}}}\varphi(d)\,2^{h/d}.
\]
The formula in fact counts all vertex-transitive tournament classes of prime order. By [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200), such an automorphism group is solvable rather than doubly transitive (arcs and reverse arcs cannot be fused). A minimal normal subgroup of a solvable primitive group is elementary abelian and regular, hence is the unique subgroup of order \(p\) here; the whole group normalizes it. Therefore isomorphisms between these tournaments are affine once translations are identified. This agrees with [McKay's tournament data](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html). This is 1, 2, 4 and 94 at \(p=5,7,11,23\). At 23 exactly two orientations are fixed by all squares; they are the Paley orientation and its converse. They form one orbit of size two; all the remaining orientations form 93 orbits of size 22. Thus the \(23{:}11\) symmetry in the [23-path research](../chanpak_23_comparison_row_20261204/README.md) is genuinely parallel to a subgroup of the quintic phase action, yet different: five has four freely moved phases, while 23 has a distinguished two-phase family amidst many others.

There is a geometric reason the Petersen part is exceptional. On any odd \(p\) labels the fixed-step duads from a cyclic ordering form a Hamiltonian cycle in \(K_p\) (for prime \(p\), at every nonzero step). The induced disjointness graph on those duads is \(\overline C_p\), since sharing a label means adjacency in the line graph of that cycle. At five \(\overline C_5\cong C_5\), but at larger odd \(p\) the induced degree is \(p-3>2\). The inverse-pair families partition all duads, but only five gives **two** pentagon families that are each themselves cycles in the disjointness graph. This limits a literal extrapolation to Hoffman–Singleton or degree 57.

## 3. The golden refinement over every power of five

Put \(Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\). Let \(m=5^k,\ k\ge1\), and consider the actual shift on \(\mathbb P^1(\mathbb Z/m)\) (primitive two-coordinate vectors up to a unit). There are exactly **two** cycles: one of length \(5^k\) and one of length \(5^{k-1}\). The latter lies above the single fixed mod-5 line. The all-depth matrix normalizer is more restrictive than the mod-5 group: at level \(k\ge2\) the exponents it induces on the cyclic projective shift are exactly
\[
 a\equiv \pm1\pmod{5^{k-1}},\qquad a\in(\mathbb Z/5^k)^\times .
\]
In particular the image of the level-25 normalizer at level 5 is dihedral of order ten, not the full \(5{:}4\). The order-four golden Frobenius slopes observed at \(p\equiv2,3\bmod5\) have **no** lift through this same projective-matrix normalizer. They can still act on purely combinatorial labels or in other, larger state spaces.

**Orbit proof.** In the ramified field \(\mathbb Q_5(\pi)\), \(\pi=\sqrt5\), let \(\varphi=(1+\pi)/2\), \(\bar\varphi=(1-\pi)/2\), and \(r=\varphi/\bar\varphi\). Normalize the valuation by \(v_\pi(\pi)=1\). Since \(v_\pi(r-1)=1\), binomial expansion gives \(v_\pi(r^n-1)=1+2v_5(n)\) for \(n\ne0\). For a prime-to-five exponent the linear term gives the valuation, and raising to the fifth power increases it by two, again with unique lowest term. Thus \(v_5(F_n)=v_5(n)\) by Binet. Also \(Q^n=F_n Q+F_{n-1}I\). For primitive \((u,v)\), its wedge with \(Q(u,v)\) is \(u^2-uv-v^2\). Its valuation is zero off the fixed mod-5 line, and exactly one above it because \(4(u^2-uv-v^2)=(2u-v)^2-5v^2\), with \(v\) a unit there. Wedge vanishing modulo \(5^k\) is equivalent to projective equality since the vectors are primitive. This proves the exact periods. Counting lifts (there are \(5^{k-1}\) over each of six points) proves the single orbit in each part.

**Lift proof.** Projective conjugacy preserves \(\operatorname{tr}^2/\det\). For \(Q^a\) its value is \(r^a+r^{-a}+2\), and the difference from that of \(Q\) factors as
\[
 r^a+r^{-a}-r-r^{-1}=\frac{(r^a-r)(r^a-r^{-1})}{r^a}.
\]
Its 5-adic valuation is \(1+v_5(a-1)+v_5(a+1)\), with the obvious interpretation at \(a=\pm1\). Since the last two terms cannot both be positive, this is the stated exponent test. Conversely, if the invariant agrees modulo \(5^k\), both traces are units, so a scalar rescaling gives the same trace and determinant. Both matrices are cyclic over the local ring: their reductions are nontrivial Jordan blocks when \(5\nmid a\), so a cyclic vector and its image form a basis even after lifting. Their companion matrices now agree, proving conjugacy. The centralizer has \(5^k\) elements projectively: trace rules out a nontrivial scalar in projective commutation, and the actual matrix centralizer is the units in \((\mathbb Z/5^k)[Q]\) modulo scalar units. These unit groups have sizes \(4\cdot5^{2k-1}\) and \(4\cdot5^{k-1}\), respectively. The shift generates the quotient because its order is \(5^k\). It follows that the level-\(k\) normalizer has order \(10\cdot5^k\) for \(k\ge2\), and its image from level \(k+1\) is the subgroup generated by \(Q\) and the conjugation \((u,v)\mapsto(-u,u+v)\). The latter sends the projective shift to its inverse. These are exactly the symmetries that lift indefinitely.

**Pisano recurrence.** The scalar \(Q^{5^k}\) has determinant \(-1\), hence its scalar entry has order four. The linear order of \(Q\) modulo \(5^k\) is \(4\cdot5^k\). Its order modulo 6 is 24 (3 modulo 2 and 8 modulo 3). Therefore
\[
 \pi(6\cdot5^k)=24\cdot5^k,\qquad \pi(30)=120 .
\]
This is CRT composition of local periods, not a binary-icosahedral group of order 120. The comparison to Coxeter numbers even fails at the next test one might want to make: \(h(E_6),h(E_7),h(E_8)=(12,18,30)\), but the Pisano periods are \(24,24,120\), whereas the respective binary polyhedral group orders are \(24,48,120\). Equal period and group order at two nodes don't determine the third.

## 4. Three groups of order 120, then 240

| Carrier | What 120 counts | What separates it |
|---|---|---|
| \(S_5\simeq \operatorname{PGL}_2(\mathbb F_5)\) | Relabelings of five roots; also the marked tournament and Petersen torsors above | 25 involutions (10 single and 15 double transpositions) |
| \(W(H_3)\simeq A_5\times C_2\) | Full icosahedron symmetry, regular on its \(20\cdot3\cdot2\) flags | 31 involutions; the extra central action can be inversion |
| \(2I\simeq\operatorname{SL}_2(\mathbb F_5)\) | Binary icosahedral group, the spin double cover of the rotation \(A_5\) | One involution, the quaternion \(-1\) |
| \(H_4\), 600-cell / dual 120-cell | 120 quaternionic roots / 120 dodecahedral facets | A root set or a facet count, not the order of the full four-dimensional symmetry group |
| Poincaré homology sphere | The deck group \(2I\) of \(S^3\to S^3/2I\) has order 120 | Also the link of \(x^2+y^3+z^5=0\) and the \(E_8\) plumbing boundary |

The [Clifford and icosian construction](https://arxiv.org/abs/1603.04805) gives a real algebraic bridge: the \(H_4\) roots can be represented by \(2I\), and a doubling with the reduced inner product gives the 240 \(E_8\) roots (120 positive after choosing a chamber). Left-right multiplication of the quaternionic roots gives \((2I\times2I)/\{(1,1),(-1,-1)\}\) of size 7,200. Quaternion conjugation gives the orientation-reversing half, yielding 14,400; the icosahedral vertex figure gives the matching upper bound. But equality with another group's order is not an equivariant identification. The [Poincaré links, plumbing and quotient descriptions](https://math.berkeley.edu/~kirby/papers/Kirby%20and%20Scharlemann%20-%20Eight%20faces%20of%20the%20Poincar%C3%A9%20homology%203-sphere%20-%20MR0537730.pdf) supply a topological bridge independent of counting. For example \(H^4(B(2I),\mathbb Z)=\mathbb Z/120\): the Gysin sequence of the oriented \(S^3\) bundle over the classifying space has middle total space homotopy equivalent to \(S^3/2I\); the restriction of its top class to the fiber is multiplication by the covering degree.

A different geometric expression is \(120=2/(1/2+1/3+1/5-1)\). This is the number of spherical triangles with angles \(\pi/2,\pi/3,\pi/5\) in the reflection tiling of the unit sphere. The reciprocal-sum rule really crosses curvatures: \( (2,3,6)\) is Euclidean and gives no finite spherical chamber count; \((2,3,7)\) is hyperbolic with area \(\pi/42\) per reflection triangle, not a finite spherical tiling. In an unrelated Euclidean application, \(120^\circ\) at an interior Steiner point means an order-three equilibrium, not an order-120 group.

### The same nine-node transfer produces 120, 30, and 133

In the [binary-icosahedral McKay diagram](https://journals.iucr.org/a/issues/2013/06/00/dm5046/dm5046fig1.html), tensor by the defining 2-dimensional representation \(V\). The graph is affine \(E_8\): center of dimension 6 and three arms of dimensions \((3),(4,2),(5,4,3,2,1)\). Let \(A\) be its adjacency, \(e_0\) the vector at the trivial representation (the far end of the last arm), and \(d\) the dimension vector. Then \(Ad=2d,\ \sum_i d_i=30,\ \sum_i d_i^2=120\). Two exact recursions use this one matrix:
* Multiplicities in \(V^{\otimes n}\) are \(A^n e_0\).
* For \(\operatorname{Sym}^n V\), they satisfy \(s_{n+1}=A s_n-s_{n-1}\), since \(V\subset\mathrm{SL}_2\) and the two-variable symmetric-power tensor identity applies. The trivial-coordinate series is \(\bigl[(I-tA+t^2I)^{-1}\bigr]_{00}=(1+t^{30})/((1-t^{12})(1-t^{20}))\). One direct check uses the determinant of a length-\(j\) arm \(1+t^2+\cdots+t^{2j}\) in both the full trivalent graph and its cofactor obtained by deleting the trivial end. The degrees \(12,20,30\) also have their geometric meaning as the sizes of the vertex, face, and edge orbits in [Klein's icosahedral invariants](https://www.mdpi.com/2073-8994/12/1/177). This is the Hilbert series of the \(E_8\) invariant ring.

The icosahedral conjugacy classes give \(2,30,40,24,24\) binary elements with absolute traces \(2,0,1,\varphi,\varphi^{-1}\). Therefore for \(n\ge1\)
\[
 \dim (V^{\otimes2n})^{2I}
 =\frac{2\cdot4^n+40+24(\varphi^{2n}+\varphi^{-2n})}{120}.
\]
The first seven values, including \(n=0\), are \(1,1,2,5,14,42,133\). The first six equal the Catalan numbers; the seventh is one greater than 132. The single new symmetric invariant of degree 12 explains that first excess. The Lucas trace \(\varphi^{2n}+\varphi^{-2n}\) here is the same golden operation that gives 3 and 7 in the quintic. The 133 is an exact additional occurrence alongside the earlier 23-to-133 tournament, but no tensor-to-Hamilton-path bijection has been proved. Finally \(P_{ij}=A_{ij}d_j/(2d_i)\) is a genuine reversible finite transfer with stationary probabilities \(d_i^2/120\). Its covariance can be controlled because one operator acts at every level, not because the counts have a common scalar label.

## 5. Other 120's and what generates them

| Occurrence | Exact mechanism or limit of the comparison |
|---|---|
| \(5!\), maximal chains of the Boolean lattice on five marks, transitive tournaments, \(A_4\) Weyl chambers | Insertion multiplies the graded inversion enumerator by \(1+t+\cdots+t^{n-1}\) at size \(n\). Evaluation at 1 forgets the grades and all edit information. |
| \(120=\binom{16}{2}=\binom{10}{3}\) | The same count is the 15th triangular and eighth tetrahedral number (index starting at 1). These are two Pascal/simplex slices, not an identity of graph or additive budgets. |
| \(\Gamma(6)=120,\ [x^5]e^x=[x^5]\sin x=1/120\) | Integration by parts and Taylor differentiation give factorials from sequential growth. The sine recurrence retains signs; evaluation at one coefficient hides that transfer. |
| \(120\) triperfect, \(\sigma(120)=360,\ s(120)=240\) | An Euler-factor identity \((1+2+4+8)(1+3)(1+5)=360\); different from the factorial recursion. CRT also gives \((\mathbb Z/120)^\times\simeq C_2^3\times C_4\) of size 32, not a period-120 group. The 240 is also the perimeter \(15+112+113\), with no arithmetic inference from the match. |
| \(\zeta(-3)=1/120,\ E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n\) | Both arise from \(B_4=-1/30\); the [\(E_8\) theta series equals \(E_4\)](https://www.mi.uni-koeln.de/NumberTheory/teaching/Seminare/Theta/pages/vortragS07.pdf), so the first shell really has 240 roots. Adams' [stable \(J\) calculation](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Adams-JX4.pdf) gives order 240 in degree 7 via the denominator of \(B_4/8=-1/240\). This is a shared Bernoulli input, not an isomorphism of roots with stable homotopy classes. |
| Regular 120-gon is constructible | \(120=2^3\cdot3\cdot5\), a power of two times distinct Fermat primes; a different cyclotomic use of two and five. |
| Square-sum 120 and 14,400 | In the [block-mean lattice](../square_sum_345_leech_divisor_balance_20261130/README.md), \((12,4,3,4,1,1)\) gives determinant \(25\prod b_i=14,400\) and covolume 120. A distinct contact lattice \(A_3\oplus A_4\oplus A_5\) has determinant 120 itself. Neither is therefore the \(H_4\) symmetry group or the Leech lattice. |
| \(120\) in the [50-address and orbit charts](../120_symmetry_and_fifty_moore_addresses_20261130/README.md) | A conditional orbit number or a quotient normalizer size must not be promoted to a degree-57 construction. In particular regular 50-address symmetry was excluded there, not the whole hypothetical graph. |

## 6. A unifying recursive question that survives the comparisons

For any proposed cross-field dictionary, retain **(i) the fine state, (ii) its local move, (iii) the group or transfer acting on it, and (iv) exactly which observable the quotient preserves**. There are three useful repeatable operations here: insertion with graded weights (the factorial/Pascal side), tensor growth with a fixed transfer (the McKay side), and lifting congruence levels with a compatibility test (the golden side). The surprise is not the scalar 120, but that the tests can succeed on one layer and fail immediately on the next: the Petersen and tournament torsors are genuinely the same equivariant set, their edit metrics differ, and the full \(5{:}4\) projective symmetry dies already at 25.

That separates three proof targets rather than declaring a grand equivalence. In Chan–Pak one can use symmetry to select or compare editable boundary data, but prime-count witnesses must be rigid and exact landing still needs a count-preserving construction. In GRH a fixed finite stochastic example illustrates what a genuine common transfer looks like; designing a numerical covariance kernel is not a proof that the arithmetic input has that transfer. In Moore lifting an equivariant table must coexist with the contact geometry across overlapping sheets, not just reproduce one orbit cardinality. The test worth reusing is whether the maps commute at the next scale, and if not, which coordinate must be restored.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,n)=>(a%n+n)%n;
const Q=[1,1,1,0],I=[1,0,0,1];
const mul=([a,b,c,d],[e,f,g,h],M)=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(x=>mod(x,M));
function matrixPower(j,m){let A=Q,U=I;for(;j;j=Math.floor(j/2),A=mul(A,A,m))if(j%2)U=mul(U,A,m);return U;}
function inverse(x,m){let a=0,b=1,r=m,s=mod(x,m);while(s){let q=Math.floor(r/s);[r,s]=[s,r-q*s];[a,b]=[b,a-q*b];}assert.equal(r,1);return mod(a,m);}
for(let k=1;k<=4;k++){
 const m=5**k;
 const key=(u,v)=>v%5===0?m+mod(v*inverse(u,m),m)/5:mod(u*inverse(v,m),m);
 const nxt=x=>x<m?key(x+1,x):key(1+5*(x-m),1);
 let sizes=[],seen=new Set;
 for(let x=0;x<m+m/5;x++)if(!seen.has(x)){let y=x,j=0;do{seen.add(y);y=nxt(y);j++;}while(y!==x);sizes.push(j);}
 assert.deepEqual(sizes.sort((a,b)=>a-b),[m/5,m]);
 for(let a=1;a<m;a++)if(a%5){const [e,f,g,h]=matrixPower(a,m);
  assert.equal(mod((e+h)**2+e*h-f*g,m)===0,mod(a-1,m/5)===0||mod(a+1,m/5)===0);
 }
 let R=I,j=0;do{R=mul(R,Q,6*m);j++;}while(R.some((x,i)=>x!==I[i]));assert.equal(j,24*m);
}

function normalize(A,m){
 const i=A.findIndex(x=>x%5!==0);assert.ok(i>=0);
 const u=inverse(A[i],m);return A.map(x=>mod(x*u,m)).join(",");
}
for(const m of [5,25]){
 const target=new Set();
 for(let a=1;a<m;a++)if(a%5)target.add(normalize(matrixPower(a,m),m));
 const normalizer=new Set(),lower=new Set();
 for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++)for(let d=0;d<m;d++){
  if((a*d-b*c)%5===0)continue;
  const G=[a,b,c,d],adj=[d,mod(-b,m),mod(-c,m),a];
  if(target.has(normalize(mul(mul(G,Q,m),adj,m),m))){
   normalizer.add(normalize(G,m));lower.add(normalize(G.map(x=>x%5),5));
  }
 }
 assert.equal(normalizer.size,m===5?20:250);
 assert.equal(lower.size,m===5?20:10);
}
for(const [m,want] of [[6,24],[12,24],[18,24],[30,120]]) {
 let a=I,n=0;do{a=mul(a,Q,m);n++;}while(a.some((x,i)=>x!==I[i]));assert.equal(n,want);
}
const perms=A=>A.length?A.flatMap((x,i)=>perms(A.filter((_,j)=>j!==i)).map(R=>[x,...R])):[[]];
const duad=(a,b)=>(1<<a)|(1<<b);
const words=perms([0,1,2,3,4]),tournaments=new Set,pentagons=new Set,roots=new Set,packets=new Set;
for(const w of words){
 const E=w.map((a,i)=>duad(a,w[(i+2)%5]));
 const C=E.slice().sort((a,b)=>a-b).join(",");
 const CC=w.map((a,i)=>duad(a,w[(i+1)%5])).sort((a,b)=>a-b).join(",");
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)assert.equal((E[i]&E[j])===0,[1,4].includes(mod(j-i,5)));
 pentagons.add(C);roots.add(E.join(","));packets.add([C,CC].sort().join("|"));
 const R=Array(5).fill(0);for(let i=0;i<5;i++)for(let j=1;j<=2;j++)R[w[i]]|=1<<w[(i+j)%5];
 tournaments.add(R.join(",")+";"+w[0]);
}
assert.deepEqual([pentagons.size,roots.size,packets.size,tournaments.size],[12,120,6,120]);
for(const [p,want] of [[5,1],[7,2],[11,4],[23,94]]){
 const h=(p-1)/2,done=new Set;let orbits=0;
 for(let m=0;m<2**h;m++)if(!done.has(m)){
  for(let a=1;a<p;a++){let M=0;for(let i=1;i<=h;i++){
   const x=mod(a*(m>>(i-1)&1?i:-i),p);if(x<=h)M|=1<<(x-1);
  }done.add(M);}
  orbits++;
 }
 assert.equal(orbits,want);
 for(let d=1;d<=h;d++){
  const s=x=>x===0?d:x===d?0:x;
  const orient=(x,y)=>mod(y-x,p)<=h;let edits=0;
  for(let x=0;x<p;x++)for(let y=x+1;y<p;y++)edits+=orient(x,y)!==orient(s(x),s(y));
  assert.equal(edits,4*d-1);
 }
}

function polyAdd(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n));}
function polyMul(a,b){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
const arm=j=>Array.from({length:2*j+1},(_,i)=>i%2?0n:1n);
const prod=xs=>xs.reduce(polyMul,[1n]);
function star(arms){
 let f=polyMul([1n,0n,1n],prod(arms.map(arm)));
 for(let i=0;i<arms.length;i++)f=polyAdd(f,polyMul([0n,0n,-1n],prod(arms.map((j,k)=>arm(k===i?j-1:j)))));
 return f;
}
const mon=(d,s)=>[1n,...Array(d-1).fill(0n),s];
const lhs=prod([star([1,2,4]),mon(12,-1n),mon(20,-1n)]);
const rhs=polyMul(star([1,2,5]),mon(30,1n));
assert.deepEqual(lhs,rhs);

const adj=Array.from({length:9},()=>[]);
for(const [i,j] of [[0,1],[0,2],[2,3],[0,4],[4,5],[5,6],[6,7],[7,8]]){adj[i].push(j);adj[j].push(i);}
const d=[6,3,4,2,5,4,3,2,1];
for(let i=0;i<9;i++)assert.equal(adj[i].reduce((s,j)=>s+d[j],0),2*d[i]);
assert.equal(d.reduce((s,x)=>s+x*x,0),120);assert.equal(d.reduce((s,x)=>s+x,0),30);
const apply=x=>adj.map(row=>row.reduce((s,i)=>s+x[i],0n));
let prev=Array(9).fill(0n),s=prev.slice();s[8]=1n;let ten=s.slice(),returns=[];
for(let n=0;n<=120;n++){
 if(n%2===0)returns.push(ten[8]);
 let count=0n;for(let r=0;r<=1;r++)for(let j=0;12*j+30*r<=n;j++)if((n-30*r-12*j)%20===0)count++;
 assert.equal(s[8],count);
 [prev,s]=[s,apply(s).map((x,i)=>x-prev[i])];ten=apply(ten);
}
assert.deepEqual(returns.slice(0,7),[1n,1n,2n,5n,14n,42n,133n]);
console.log("Checked Pisano towers, both projective orbits, lift criteria, the three marked 120 sets, prime packets, and the McKay recursions.");
```
