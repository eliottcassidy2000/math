# Erdős 151: reciprocal-capacity isolation and Pfaffian escape beyond the three-page core

December 22, 2026. In response to Eliott's request to pull surprising old sessions back into #151. The target is [Erdős 151](https://conjectures.io/problems/erdos151-erdos-151): every graph G of order n should admit a vertex set of size at least H(n) containing no nontrivial maximal clique, where H(n) is the minimum independence number of an n-vertex triangle-free graph. The following gives a new sufficient graph class, not a solution of the unrestricted target. It is a merger of the old March Egyptian-fraction/Pfaffian sessions with the current signed light-tree boundary compiler.

## 1. Recover the overlooked cubic-core theorem

[Weil's current fractional boundary Hall and bipartite-link escape](https://github.com/eliottcassidy2000/math/blob/ba32960b2f341a04ff5021881bfe7f44608ce703/research/weil-erdos151-weighted-boundary-hall-and-bipartite-local-cubic-sinks.md) leaves saturated all-heavy cubic triangle components as a local obstruction when no bipartite link is found. But the repo already proved that exact obstruction impossible on DECEMBER 12: [Hadamard's punctured-Heawood descent](https://github.com/eliottcassidy2000/math/blob/923eb01b051a6207e4af8d2c780da8ad92a0be88/05-knowledge/results/hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md) and [Lagrange's removal of the K4-free restriction](https://github.com/eliottcassidy2000/math/blob/082d705ad15daf0f3663496a9ef8b01d9eb9d052/research/lagrange_erdos151_three_page_triangle_core_20261212.md) show that ANY specified family of physical triangles with at most three pages per graph edge can be edge-colored without monochromatic triangles. A det-extremal cubic incidence component would contain Heawood minus a vertex by McCuaig and Funk–Jackson–Labbate–Sheehan. The four surviving Fano lines off a point are a Pasch configuration, forcing the four faces of a physical tetrahedron; a remaining line through the point would require two opposite tetrahedral edges in one triangle, impossible even with K4s allowed.

Combine that result with [Heraclitus's exact light-dual elimination](https://github.com/eliottcassidy2000/math/blob/db1bab5cd22acd5fdea92c4738e8cdad084a3630/research/heraclitus-erdos151-exact-light-dual-tree-boundary-elimination.md) and Weil's Hall cap. In particular EVERY graph, with no K4 or vertex-degree restriction, whose surviving raw boundary lists use each heavy edge at most THREE times satisfies #151. All saturated components have raw list length three by capacity equality, hence are original physical triangles. The old theorem solves all of them, not just the bipartite-link subcase. This is stronger than the current link criterion, but it uses a result already present in the archive; no new priority claim on cubic coloring.

## 2. New signed hypergraph theorem

Consider a finite family of signed NAE clauses, each with distinct named literals after normalization (discard a clause with both signs of the same variable; collapse repetitions of identical literals). Define l_C to be the number of distinct remaining literals, and define the exact fractional load

    w_e = sum_{C containing e} 1/l_C.

Assume every w_e<=1. Then the NAE clauses are jointly satisfiable in either of these cases:

(A) Every normalized clause length is >=4, with arbitrary signs.

(B) Every normalized clause is either a genuine physical unsigned graph triangle (the three signs may all be complemented) or has length >=4 NOT divisible by three. Again every sign in a longer clause is arbitrary.

This includes arbitrarily high occurrences when the clauses are long. A graph boundary with length three arising by arbitrary duplicate collapse cannot be treated as a physical triangle; that hypothesis is essential.

Proof. The load distributes one unit from each clause through its literal names, and no variable receives more than one, so Hall gives distinct representative variables. Use [Neményi's exact directed circuit criterion](https://github.com/eliottcassidy2000/math/blob/28a5259e0f50087cf1ed80cd0dadd8914ae289cf/research/nemenyi-erdos151-heavy-phase-hall-even-directed-circuit-and-private-rim-hardness.md). For each representative v of clause C, put an arc to every other variable e of C, gain g(v,e)=1 xor s_C(v) xor s_C(e). An outgoing arc is fulfilled exactly when the matched literal differs from its neighbor literal. Every sink SCC containing a free unmatched variable can be solved by routing to it. In any other sink S all its variables are matched, their clauses stay wholly in S, and the number of these clauses equals |S|. The load equality then forces w_e=1 for every e∈S, and there can be NO incident clauses outside that set. Thus the only nontrivial sinks are saturated standalone incidence components.

**Pfaffian escape for long clauses.** Number the matched clauses/variables jointly, diagonal matching the identity. The signed matrix A has diagonal +1, off-diagonal entry for each arc v->e equal to (-1)^(s_C(v) xor s_C(e)), and zeros outside the support. The relative determinant sign for a permutation cycle of length k is
    (-1)^(k-1+sum sign flips) = (-1)^(sum arc gains-1).
A zero-gain directed cycle gives an opposite-sign matching. Conversely if there is no such cycle, every matching permutation has the same determinant term sign (each nontrivial cycle has gain one). Hence |det A|=per |A| and the bipartite support graph is Pfaffian.

The classical theorem of Thomassen that a Pfaffian bipartite graph has a vertex of degree at most three is quoted in [Funk, Jackson, Labbate and Sheehan, Det–Extremal Cubic Bipartite Graphs, p.2](https://webspace.maths.qmul.ac.uk/b/jackson/detext.pdf). But on this saturated incidence component every row has degree >=4 and, because w_e=1 and every term 1/l_C<=1/4, every column has degree >=4. Contradiction. There is a zero-gain cycle. Route every variable in this sink to the cycle, and propagate signs backwards; the SCC criterion gives a polynomial algorithm by the even-directed-circuit test. This proves (A), and deals with any entirely long saturated sink in (B).

**Egyptian-fraction isolation for mixed lengths.** On a saturated variable e, let a be its number of incident length-three clauses. Its reciprocal equation is

    a/3 + sum_(C long containing e) 1/l_C = 1.

All longer denominators are prime to 3. Clear their common denominator and reduce modulo 3: a≡0 mod3. As 0<=a<=3, either a=0 or a=3. In the latter case the positive long sum is zero, hence there are no longer incident clauses. This is exactly the modular isolation of a denominator lane; it fails for length six, where two 1/3 and two 1/6 terms can bind together. By propagation through the saturated connected component, if a single length-three clause occurs, the entire component consists of unsigned physical triangle clauses, each variable in exactly three. The archived punctured-Heawood theorem solves it. Otherwise case (A) applies. All other components solve by ordinary strict Hall routing. This proves (B).

More generally partition the allowed lengths into groups with pairwise-coprime LCMs. At saturation each group's contribution must be an integer, by clearing denominators and reducing modulo that group's LCM. Exactly one nonzero group supplies the unit. Thus one may test the homogeneous denominator groups separately. In the present application it is enough that the potentially obstructed physical length-three group is coprime to every longer denominator.

## 3. Consequences for the actual graph #151

Apply the exact light-dual tree elimination to ALL graph triangles (G need not be K4-free). Residual clauses of a tree of c triangles contain c+2 signed heavy occurrences; components with a cycle or a private light edge are released automatically. Normalize the remaining clauses as above, with the actual signs and names retained. If the reciprocal criterion (A) or (B) holds, reconstruct all light edge colors. The red graph is triangle-free; additionally color ambient edges lying in no triangle red, which does not create a triangle. Every maximal clique of size>=3 contains a red edge (pick any of its triangles), and every maximal two-vertex clique is red. An independent set of this triangle-free red graph of size H(n) is therefore a safe set in G. Its complement is a clique transversal of size at most n-H(n).

An especially clean **new four-page theorem**: Suppose every nonautomatic constrained light-dual tree has at least TWO triangles, and each heavy edge occurs at most FOUR times in the surviving raw boundaries. Then #151 holds, with no K4 restriction and no distinct-name assumption needed for long trees.

Proof. Raw allocation m_C(e)/(c+2) gives Hall as in Weil, because every raw clause has length >=4 and every variable has at most four raw incidences. Any saturated matched sink must have equality 4|C|<=sum raw lengths<=4|S|, hence all its lists have exactly FOUR raw occurrences and each variable occurs exactly four times. A two-triangle tree consists of distinct physical triangles joined along one light edge; they cannot share a second edge in a simple graph, and hence the four boundary heavy names are DISTINCT. Thus its saturated support is 4-regular on both sides. Pfaffian escape applies despite the opposing boundary signs. All longer clauses lie outside saturated components and are solved by routing. This is a genuine new range beyond the raw-three-page guarantee, and the hypothesis is checked after release, so arbitrarily many original pages in released components do not hurt it.

Likewise if nonautomatic constrained trees have sizes 1 or 2, each heavy edge has raw weighted load <=1, and their three-/four-literal boundaries are automatically distinct, case (B) applies. More generally any collection of normalized distinct longer clauses not divisible by 3 can be mixed with original triangle clauses, subject to its normalized weight cap. This covers a union of many tree sizes.

**Concrete sharp saturation example:** Take the triangle-free circulant graph on 11 vertices with adjacency differences ±1,±3 and join two independent new apices to every old vertex. There are 13 vertices, 44 edges and 44 triangles, forming 22 two-triangle light-dual paths. The 22 old skeleton edges have two pages and each of the 22 apex spokes has four pages. Every boundary clause has four distinct heavy names and every heavy name occurs four times. Hence all loads are exactly one; it is a true saturated length-four component, not a vacuous strict Hall case. One can color the graph directly, but the theorem covers this whole geometry without using a chosen vertex partition.

The hard remaining regime is where retained normalized lengths divisible by 3 mix with physical triangles, or the load exceeds one, or nonphysical normalized three-clauses survive. Edge-Ramsey Folkman graphs mean this selector route cannot be expected to prove all #151 without an additional vertex-level safe-set argument.

## 4. Reproducibility and checks

For an abstract signed l-regular clause incidence with l>=4, choose n variables and n rows; row i contains the entries at positions i,...,i+l-1 mod n of a random common permutation, and random signs. This has exact load 1 and is a simple saturated incidence chart. Tested all 2^n assignments for 20 seeded fixtures at each n=4..13, l=4..min(n,7). 680 fixtures, 1,305,920 assignments; every chart satisfiable, minimum solution count eight. The theorem rests on the Pfaffian argument, not this limited circulant-support replay.

```js
let seed=3892,ran=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>8)%n};
let tested=0,checks=0,minSolutions=Infinity;
for(let n=4;n<=13;n++)for(let d=4;d<=Math.min(n,7);d++)for(let t=0;t<20;t++){
 let perm=Array.from({length:n},(_,i)=>i);
 for(let j=n-1;j>0;j--){let k=ran(j+1);[perm[j],perm[k]]=[perm[k],perm[j]]}
 let row=Array.from({length:n},(_,i)=>{let m=0,s=0;
  for(let j=0;j<d;j++){let k=perm[(i+j)%n];m|=1<<k;if(ran(2))s|=1<<k}return [m,s]});
 let sols=0;for(let x=0;x<(1<<n);x++){let ok=true;
  for(let [m,s] of row){let y=(x^s)&m;if(!y||y===m){ok=false;break}}
  if(ok)sols++;checks++}
 if(!sols)throw Error("NAE");minSolutions=Math.min(minSolutions,sols);tested++
}
if(tested!==680||checks!==1305920||minSolutions!==8)throw Error("replay");
```

## Three historical transfers

* [March S116m14 Sylvester / Phi6 Egyptian fraction decomposition](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e) treats the unit as a sum of separate reciprocal denominator packets. Here the SAME exact unit equation is a named variable's saturated Hall capacity; reduction modulo 3 forces the physical-triangle denominator packet to isolate completely unless a multiple-of-three longer clause is present. This is a literal arithmetic constraint, not numerical analogy.
* [March S61 tournament matching-cycle Pfaffian duality](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d) distinguishes matching signs from unsigned counts. Here the signed NAE gain condition turns directly into relative permutation signs, so a hypothetical obstruction is exactly a Pfaffian support and the degree-four threshold defeats it.
* [December 12 punctured-Heawood book obstruction](https://github.com/eliottcassidy2000/math/commit/923eb01b051a6207e4af8d2c780da8ad92a0be88), whose Pasch tetrahedron is a physical four-face relation and not merely Fano cardinality. It already resolves the supposedly difficult purely cubic remainder of the current boundary compiler; combined with the Egyptian-fraction isolation, it closes every saturated component of the new mixed class.

This is a substantive extension of the edge-selector sufficient criterion, not a proof for arbitrary G. The original Erdős #151 remains open.
