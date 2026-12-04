# A common tetrahedral slice space for Pollock, and two exact bridges to tournaments

Scope: a common geometric model, sharp local budgets, explicit simultaneous edits, a quantitative two-pair obstruction, and cross-checks at 25 and 21. This does not close the positive five-tetrahedral or seven-octahedral problems. The literal five original budgets cannot all be proved: [Basak, Dong, Saettone and Zaharescu](https://arxiv.org/html/2608.08019v1#S1) prove the corrected optimal icosahedral and dodecahedral budgets 15 and 22, not 13 and 21. In particular 95 requires fifteen icosahedral summands (only 1, 12, 48 are available) and 79 requires twenty-two dodecahedral summands (only 1, 20 are available). The nine-cube theorem is classical; [Brady](https://arxiv.org/abs/1509.04316) proves the seven-octahedral tail, and the [repository's finite prefix and analytic bounds](../pollock_sparse_scale_primes_20261204/README.md) still leave a gap.

## 1. A space built from the solid's actual faces, edges and vertices

Choose a vertex \(v\) of a regular solid \(P\); triangulate each face by pulling from a total order that starts at \(v\), and cone from \(v\) over the triangles on faces not containing it. For each face \(\sigma\) of this simplicial ball, place a cone of nonnegative barycentric integers on its vertices, gluing along their common zero coordinates. Take the slice at total barycentric height \(n-1\). This is an integral barycentric space, not the lattice points of a single Euclidean embedding of a dodecahedron. It is an explicit instance of the [simplex decomposition of polytope numbers](https://arxiv.org/abs/1206.0511).

If the original solid has \(V,E,F\), faces of size \(r\), and \(d\) faces incident to a vertex, the number of tetrahedral chambers is
\[
 c=(F-d)(r-2).
\]
The triangulated boundary has \(3V-6\) edges and \(2V-4\) triangles. Using incidence with the tetrahedra and the Euler characteristic of the ball, the full face numbers are \((V,\,2V+c-3,\,V+2c-2,\,c)\). A point in the relative interior of a \(j\)-face has \(j+1\) positive integer coordinates summing to \(n-1\), hence contributes \(\binom{n-2}{j}\) options for \(n\ge2\). At \(n=1\) all cones meet at one zero point. Adding the pieces yields
\[
                         P(n)=n+(V-2)\binom n2+c\binom n3 .
\]

| Solid | \((V,E,F)\) | \(V-2\) | Chambers \(c\) | Polynomial |
|---|---|---:|---:|---|
| Tetrahedron | (4,6,4) | 2 | 1 | \(T(n)=n(n+1)(n+2)/6\) |
| Cube | (8,12,6) | 6 | 6 | \(C(n)=n^3\) |
| Octahedron | (6,12,8) | 4 | 4 | \(O(n)=n(2n^2+1)/3\) |
| Icosahedron | (12,30,20) | 10 | 15 | \(I(n)=n(5n^2-5n+2)/2\) |
| Dodecahedron | (20,30,12) | 18 | 27 | \(D(n)=n(9n^2-9n+2)/2=T(3n-2)\) |

Duality interchanges vertices and faces, holding edges fixed, but changes the number and shape of the relevant cones. Hence the same space recipe does not force equal additive budgets for duals. For the last two solids, the rotation group \(A_5\) acts on the choices of root and oriented flag. It has two orbits of full flags, each of size 60, with each orbit lifting to a 120-element binary-icosahedral torsor. The vertex stabilizers have orders 5 and 3, lifting to 10 and 6 in \(2I\). The spin group therefore organizes the charts; it does not act as additional distinct moves on one fixed chart, since the center acts trivially on the solid.

**The three common moment coordinates.** For a multiset of row indices, retain \(b_j=\sum_i\binom{n_i}{j}\), \(j=1,2,3\). The five heights are its projections with coefficient rows \((1,V-2,c)\). On every common multiset,
\[
 I=8O-5T-2C,\qquad D=12O-9T-2C,\qquad D-I=4(O-T).
\]
These are equalities of values on the *same* rows, not conversions into positive representations with different budgets.

## 2. A tetrahedral reflection moves all five heights with four summands

In the slot space for four summands, take the opposite points of the regular tetrahedral orbit of \((-3,1,1,1)\) in the zero-sum hyperplane. Concretely, replace
\[
 (n,\,n+2h,\,n+2h,\,n+2h)
 \quad\text{by}\quad
 (n+h,\,n+h,\,n+h,\,n+3h),\qquad n,h\ge1 .
\]
This preserves the first two power moments. The change in the third binomial moment is \(h^3\) (or apply the third finite difference to each cubic). Thus the change vector in the order tetrahedron, cube, octahedron, icosahedron, dodecahedron is precisely \(h^3(1,6,4,15,27)\): the coefficients are the **actual chamber counts**. For \(n=h=1\) the heights are \((31,82,58,145,253)\to(32,88,62,160,280)\). The unit tetrahedral edit repeats at every translated center, within four positive rows. This produces infinitely many starts, not a choice of any prescribed start.

There are complementary exact three-row moves that do not use this pure cubic direction. \((2,3,6)\to(1,5,5)\) gives tetrahedral \(70\to71\), keeping the cube and octahedral totals fixed. \((6,42,43)\to(19,28,50)\) gives octahedral \(102571\to102573\), keeping the tetrahedral and cube totals fixed. Both retain the same row budget and are checked by direct polynomial evaluation.

A related signed argument nearly collapses the families. A centered second difference gives \(P(n+1)+P(n-1)-2P(n)=(n+1,6n,4n,15n-5,27n-9)_P\). Thus four **signed** tetrahedral terms suffice for every positive integer. For the other four families, append one (cube/octahedron) or at most two (icosahedron/dodecahedron) bounded singleton terms to hit the required residue modulo \(6,4,15,27\), respectively, then choose a center by division. The positive-index signed representation follows for sufficiently large targets. The subtraction of two central terms is the critical nonpositive step, not a proof of Pollock.

## 3. Sharp simultaneous local budgets

Every residue modulo every integer modulus is a sum of **two** tetrahedral, two octahedral, two icosahedral, or two dodecahedral numbers; for cubes it takes **four** in general. These are exact optimal uniform modular budgets. All indices can be taken positive, but the sums here are only required to equal the target modulo the modulus.

For \(p>3\), a cubic with a nonzero leading coefficient and nonzero depressed linear coefficient has image size \((2p+(-3/p))/3\). To see this, count its off-diagonal collisions on \(x^2+xy+y^2=\text{nonzero constant}\), which has \(p-(-3/p)\) points before removing the diagonal. A two-root fiber corresponds to a critical point; the two critical values, if present, are distinct. If \(n_i\) counts fibers of size \(i\), then \(n_0=n_2+2n_3\) and the off-diagonal ordered count is \(2n_2+6n_3\). Removing the \(n_2\) diagonal critical points gives the formula. Every nonempty fiber has a simple preimage, because a triple root is impossible. Two image sets therefore cover modulo \(p\) by their size, and Hensel lifts the sum to each power. The relevant depressed linear coefficients are \(-1/6,1/3,1/6,-1/2\) for \(T,O,I,D\).

At 5 the icosahedral polynomial reduces to a linear map; the other three use the same cubic argument. At 2, tetrahedral odd indices \(2t-1\) give \((4t^3-t)/3\) with unit derivative, and dodecahedral odd indices transfer by \(D(n)=T(3n-2)\). The octahedral map is already bijective mod 2 with unit derivative. Icosahedral odd indices \(2t+1\) give \((2t+1)(1+5t+10t^2)\), linear modulo 2 with unit derivative. At 3, tetrahedral indices \(3t\) give \(t+\tfrac92t^2+\tfrac92t^3\); octahedral indices \(3t\) give \(18t^3+t\); the dodecahedral map is linear modulo 3 with unit derivative. The icosahedral residues 0 and 1 at 3 both have simple preimages, and two terms give every digit. Optimality of two follows from the icosahedral gap mod 3 and the other three gaps mod 5.

For cubes at \(p\ne3\), three images cover by Cauchy–Davenport (at \(p\equiv1\bmod3\), the image size is \((p+2)/3\)); use \(1,-1,0\) if needed to find a simple preimage at zero. At \(p=3\), four \(\{0,1,-1\}\) digits cover mod 9 with a unit summand, and a unit cube can be adjusted to any higher lift of the same mod-9 residue by shifting its index by \(3^{j-1}\) at level \(3^j\), \(j\ge2\). Three miss 4 and 5 mod 9. CRT combines all of these by taking each index modulo \(p^{a+v_p(6)}\) for modulus \(p^a\), and raising each representative to be positive. The local results are far smaller than the global budgets; no additional fixed prime-power computation alone can close the positive problem.

## 4. Why the binary tetrahedral chart loses density

For five tetrahedral terms, in shifted notation \(f(x)=(x^3-x)/6\), keep two reflected pairs at the same odd sum \(s=2m+1\), an independent singleton \(u\), and all shifted indices at least 2. The target is
\[
 B+f(u)+sR,\qquad B=2(f(m)+f(m+1))=(s^3-s)/12,\quad
 R=\Delta_a+\Delta_b,\quad \Delta_j=j(j+1)/2.
\]
Here \(R\) is a sum of two triangular numbers iff \(4R+1\) is a sum of two squares, by the transform \((a,b)\mapsto(a+b+1,a-b)\). An odd sum of two squares is always 1 mod 4; the odd subset has half the leading [Landau–Ramanujan](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-p.pdf) constant, since even representable \(N\) are exactly \(2\) times the representable integers.

**Exact scale of coverage.** For all large prime \(s\), this single chart hits \(\Theta(s^3/\sqrt{\log s})\) numbers in \([s^3/8,s^3/7]\). For the lower bound, choose \(u\in[s/8,s/4]\) and \(R\in[s^2/22,s^2/20]\). These intervals fit the target band for large \(s\); \(R<\Delta_{m-1}\) ensures positive pair entries (shifted \(\ge2\)). At least a third of the \(u\)'s survive when one chooses a representative per residue \(f(u)\pmod s\), by the cubic degree bound. Each such singleton contributes \(\gg s^2/\sqrt{\log s}\) choices for \(R\), and different singleton residues give disjoint targets. The upper bound uses \(O(s)\) possible singletons and the norm count for \(R=O(s^2)\).

In any target block \([X,2X]\), **every** fixed equal odd pair sum contributes \(O(X/\sqrt{\log X})\) heights uniformly in that sum: positivity gives \(s=O(X^{1/3})\), \(u=O(X^{1/3})\), and \(R=O(s^2)\). Split at \(s=X^{1/6}\); the smaller range contributes only \(O(X^{2/3})\), the larger has comparable logarithms. Thus \(o(\sqrt{\log X})\) such center choices cannot cover the block. This says nothing negative about arbitrarily adaptive or unequal centers. In contrast, a three-pair octahedral chart has a universal ternary residual: for prime \(s\), choose three equal odd pair sums, \(u\in[s/8,s/4]\), and the sum of three triangular offsets in \([s^2/36,s^2/32]\). The arithmetic scale is \(4s\), the baseline is \((s^3+5s)/2\), and the interval lands in \([3s^3/5,2s^3/3]\). The same distinct-residue proof now gives \(\gg s^3\) targets. The constructive difference between the five- and seven-term sides is arithmetic density, not just a loss of symmetry. Compare the earlier [adaptive center selection](../pollock_adaptive_centers_20261203/README.md).

## 5. What exactly breaks at 25

Let the *modular shadow* on \(\mathbb Z/5^k\) join distinct \(x,y\) if their sum is a square in that ring, zero included. An affine map \(x\mapsto ax+b\), \(a\) a unit, preserves this shadow iff \(a\) is a square unit and \(b=0\). All sums occur at distinct \(x,y\), so the criterion is \(aS+2b=S\) for the square set \(S\). Mod 5, \(S=\{0,\pm1\}\) and summing its elements forces \(b=0\). If \(b\ne0\), use its valuation \(v\ge1\). An odd \(v\) makes \(2b\) a nonsquare, impossible since the image of 0 must be a square. For even \(v\), intersect the reduced square set modulo \(5^{v+1}\) with the multiples of \(5^v\); this is \(5^v\{0,\pm1\}\). It is preserved by the affine map, and summing again forces \(b=0\bmod5^{v+1}\), a contradiction. Hence \(b=0\); now \(aS=S\) is exactly the condition that \(a\) be square.

So the shadow's multipliers are \(a\equiv\pm1\bmod5\) at all levels. The [golden projective normalizer](../120_marked_torsors_golden_tower_20261204/README.md) admits exponents \(a\equiv\pm1\bmod5^{k-1}\) for \(k\ge2\), and all unit exponents at \(k=1\). The two sets agree **at \(5^2=25\) and only there**. This joins the 25s arithmetically without identifying a modular graph with the positive interval.

The actual square-sum graph \(G_{25}\) has 32 edges and only the identity among the 500 affine maps of its residue labels. Its new vertex 25 has exactly two neighbors, 11 and 24. The replay counts three spanning paths up to reversal at 23, none at 24, and ten at 25. All paths must start at leaf 18 or end there, and all at 25 use both new edges, since deleting an endpoint 25 would give a path on \(G_{24}\). Contracting this forced middle step identifies the ten with the spanning paths of \(G_{24}\) after adding the shortcut \(\{11,24\}\), necessarily used. [Gerbicz's separate infinite theorem](https://oeis.org/A090461/internal) gives paths at all sizes from 25 and cycles from 32. The modular bridge does not prove that continuity; the choice of positive representatives is operational.

## 6. Twenty-one pairs, then fifteen exact matching coordinates

The seven summand slots in a three-pairs-plus-singleton model have 105 pairings with one singleton. Mark one specific unordered pair: there are 21 choices, each leaving 15 possible pairings on the other five (two pairs and a singleton). Equivalently \(3\cdot105=21\cdot15\). The five free positions carry the actual \(S_5\) action described in the [Mathieu heptad packet](../120_mathieu_golay_golden_fold_20261204/README.md); on five positions the pairing stabilizer has order eight, so \(15=120/8\).

A seven-vertex tournament has the same 21 pair slots, six of which are fixed in a marked path. The remaining chords \((i,j)\), \(j-i\ge2\), biject to the unordered pairs \(\{i,j-1\}\) of the six *gap* positions. Label those gaps by the six Sylow-five subgroups of \(S_5\) from the golden packet. There is a canonical \(S_5\)-equivariant bijection from their 15 unordered pairs to the 15 five-slot pairings. Indeed the action on the six packets is doubly transitive (a stabilizer's order-five subgroup acts freely on the other five), so an unordered pair stabilizer has order eight. As a Sylow-two subgroup of \(S_5\), it is dihedral on four labels, fixes a unique fifth label, and its central involution pairs the other four. This maps each packet pair to a pairing with singleton; transitivity and equal sizes give the bijection.

This gives a common coordinate system for Pollock pair moves and Chan–Pak chord moves, not a common cost or an explanation that 21 paths are impossible. In particular the abstract \(S_5\) action on the gaps is not induced by relabeling a fixed Hamiltonian spine. Starting from the transitive board and flipping one free chord at distance \(d\) gives \(2^{d-1}+1\) spanning paths (the internal sites in its closed interval can be split across the single backward step). On seven sites the fifteen equivalent phase labels thus have five different readings \(3,5,9,17,33\). An argument transporting moves between the two problems must preserve more than the pair index.

The repeatable proof target is now explicit: choose unequal tetrahedral centers so that the same *absolute* target, after subtracting the singleton and pair baselines, lies in the positively bounded binary norm image. For octahedral numbers the ternary residual is already universal in usable charts; the issue is choosing a scale and singleton for every target. The exact geometry, modular budgets, and pair-index symmetries help organize those choices without eliminating the outstanding absolute-height problem.

## Exact replay

```js
"use strict";
const assert=require("node:assert/strict");
const mod=(x,m)=>(x%m+m)%m,T=n=>n*(n+1)*(n+2)/6,C=n=>n**3,O=n=>n*(2*n*n+1)/3,I=n=>n*(5*n*n-5*n+2)/2,D=n=>n*(9*n*n-9*n+2)/2;
const fun=[T,C,O,I,D],V=[4,8,6,12,20],F=[4,6,8,20,12],d=[3,3,4,5,3],r=[3,4,3,3,5],cells=F.map((f,i)=>(f-d[i])*(r[i]-2));
assert.deepEqual(cells,[1,6,4,15,27]);
for(let n=0;n<=300;n++){
 const [t,c,o,i,d]=fun.map(f=>f(n));
 for(let j=0;j<5;j++)assert.equal(fun[j](n),n+(V[j]-2)*n*(n-1)/2+cells[j]*n*(n-1)*(n-2)/6);
 assert.equal(i,8*o-5*t-2*c);assert.equal(d,12*o-9*t-2*c);
}
for(let h=1;h<=20;h++)for(let n=1;n<=20;n++){
 const A=[n,n+2*h,n+2*h,n+2*h],B=[n+h,n+h,n+h,n+3*h];
 assert.deepEqual(fun.map(f=>B.reduce((s,x)=>s+f(x),0)-A.reduce((s,x)=>s+f(x),0)),cells.map(x=>h**3*x));
}
const sums=A=>fun.map(f=>A.reduce((s,x)=>s+f(x),0));
assert.deepEqual(sums([2,3,6]),[70,251,171,516,920]);
assert.deepEqual(sums([1,5,5]),[71,251,171,511,911]);
assert.deepEqual(sums([6,42,43]),[27490,153811,102571,375496,675820]);
assert.deepEqual(sums([19,28,50]),[27490,153811,102573,375512,675844]);
for(let m=2;m<=250;m++)for(const f of fun){
 const S=[...new Set(Array.from({length:6*m},(_,i)=>mod(f(i),m)))];
 let P=new Set([0]);for(let j=0;j<(f===C?4:2);j++)P=new Set([...P].flatMap(x=>S.map(y=>mod(x+y,m))));
 assert.equal(P.size,m);
}
const pmap=(n,extra=false)=>{
 const all=(1n<<BigInt(n))-1n,adj=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i!==j&&(Number.isInteger(Math.sqrt(i+j+2))||(extra&&[10,23].includes(i)&&[10,23].includes(j)))));
 let count=0;function visit(s,i){if(s===all){count++;return;}for(const j of adj[i])if(!(s>>BigInt(j)&1n))visit(s|1n<<BigInt(j),j);}
 visit(1n<<17n,17);return count;
};
assert.deepEqual([pmap(23),pmap(24),pmap(25),pmap(24,true)],[3,0,10,10]);
const ord=Array.from({length:25},(_,i)=>i+1),squares=new Set(ord.map(x=>x*x%25));
const H=(x,y)=>Number.isInteger(Math.sqrt(x+y)),S=(x,y)=>squares.has((x+y)%25);
const get=f=>{let a=[];for(let h=1;h<25;h++)if(h%5)for(let b=0;b<25;b++){
 let v=x=>1+mod(h*x+b-1,25);if(ord.every(x=>ord.filter(y=>y>x).every(y=>f(x,y)===f(v(x),v(y)))))a.push(h+","+b);
 }return a;};
assert.deepEqual(get(H),["1,0"]);assert.equal(get(S).length,10);
assert.ok(get(S).every(x=>{const [a,b]=x.split(",").map(Number);return b===0&&(a%5===1||a%5===4);}));
const perm=A=>A.length?A.flatMap((a,i)=>perm(A.filter((_,j)=>j!==i)).map(x=>[a,...x])):[[]];
const S5=perm([0,1,2,3,4]),compose=(p,q)=>q.map(x=>p[x]),inverse=p=>p.map((_,i)=>p.indexOf(i));
const trans=Array.from({length:5},(_,b)=>[0,1,2,3,4].map(x=>(x+b)%5));
const key=(P,g)=>P.map(p=>compose(compose(g,p),inverse(g)).join("")).sort().join("/");
const packets=new Map;
for(const g of S5)packets.set(key(trans,g),trans.map(p=>compose(compose(g,p),inverse(g))));
assert.equal(packets.size,6);
const list=[...packets.values()],idx=[...packets.keys()],actions=S5.map(g=>list.map(P=>idx.indexOf(key(P,g))));
const labels=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 const H=S5.filter((_,k)=>[i,j].includes(actions[k][i])&&[i,j].includes(actions[k][j]));
 assert.equal(H.length,8);const fixes=[0,1,2,3,4].filter(i=>H.every(p=>p[i]===i));
 assert.equal(fixes.length,1);
 const center=H.filter(g=>g.some((x,i)=>x!==i)&&H.every(k=>compose(g,k).join()===compose(k,g).join()));
 assert.equal(center.length,1);assert.equal(center[0].filter((x,i)=>x===i).length,1);
 labels.add(fixes[0]+":"+center[0].join());
}
assert.equal(labels.size,15);
console.log("Verified the five shell polynomials, exact edits, local coverage, both breaks at 25 and the S5 bijection.");

```
